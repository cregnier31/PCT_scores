"""Polar grid collocation, replacing Canvas and the geometry/IDW routines."""

import numpy as np
from scipy.spatial import cKDTree


def unit_vectors(lon, lat):
    """Cartesian positions on the unit sphere; chord distances rank arc distances."""
    lon, lat = np.deg2rad(lon), np.deg2rad(lat)
    coslat = np.cos(lat)
    return np.stack((coslat * np.cos(lon), coslat * np.sin(lon), np.sin(lat)), axis=-1)


class PolarGrid:
    """Grid arrays use NetCDF/Python order (y, x).

    Find the containing quadrilateral, choose its nearest valid ocean vertex
    (equivalent to maximizing inverse-distance weights), and search up to two
    grid indices around entirely dry cells. The outermost row/column is
    excluded from the ocean canvas just as in GenereCanvas.
    """

    def __init__(self, lon, lat, mask, *, workers=1):
        self.lon = np.asarray(lon, dtype=np.float64)
        self.lat = np.asarray(lat, dtype=np.float64)
        mask = np.asarray(mask)
        if self.lon.ndim != 2 or self.lon.shape != self.lat.shape or self.lon.shape != mask.shape:
            raise ValueError("Grid longitude, latitude and mask must have identical (y,x) shape")
        if min(self.lon.shape) < 3:
            raise ValueError("Grid must have at least three rows and columns")
        self.shape = self.lon.shape
        self.ny, self.nx = self.shape
        self.size = self.nx * self.ny
        self.workers = workers
        coordinate_valid = (np.isfinite(self.lon) & np.isfinite(self.lat) &
                            (np.abs(self.lon) <= 360) & (np.abs(self.lat) <= 90))
        self.wet = coordinate_valid & np.isfinite(mask) & (mask != 0) & (mask != 9999)
        self.wet[[0, -1], :] = False
        self.wet[:, [0, -1]] = False
        self.canvas = np.zeros(self.shape, dtype=np.int32)
        self.canvas[self.wet] = np.arange(1, self.wet.sum() + 1, dtype=np.int32)

        # Vertex order follows the original spatial selection (SW, SE, NE, NW).
        flat = np.arange(self.size, dtype=np.int32 if self.size <= np.iinfo(np.int32).max else np.int64).reshape(self.shape)
        vertices = np.stack((flat[:-1, :-1], flat[:-1, 1:],
                             flat[1:, 1:], flat[1:, :-1]), axis=-1).reshape(-1, 4)
        self.vertices = vertices[coordinate_valid.ravel()[vertices].all(axis=1)]
        if not len(self.vertices):
            raise ValueError("Grid contains no valid quadrilaterals")
        self.xyz = unit_vectors(self.lon.ravel(), self.lat.ravel())
        # Do not materialize coordinates of all four corners of all cells.
        centres = np.empty((len(self.vertices), 3), dtype=np.float64)
        build_chunk = 8192
        for start in range(0, len(self.vertices), build_chunk):
            sl = slice(start, start + build_chunk)
            centres[sl] = self.xyz[self.vertices[sl]].mean(axis=1)
        norm = np.linalg.norm(centres, axis=-1)
        usable = norm > 1e-12
        self.vertices = self.vertices[usable]
        if not len(self.vertices):
            raise ValueError("Grid contains no usable quadrilaterals")
        self.centres = centres[usable] / norm[usable, None]
        self.tree = cKDTree(self.centres)
        # Used for fallback candidate search, not for unbounded extrapolation.
        radius = 0.
        for start in range(0, len(self.vertices), build_chunk):
            sl = slice(start, start + build_chunk)
            radius = max(radius, float(np.max(np.linalg.norm(
                self.xyz[self.vertices[sl]] - self.centres[sl, None, :], axis=-1))))
        self.radius = radius + 1e-10

    def _contains(self, lon, lat, candidates):
        """Date-line-safe convex cell test in local lon/lat coordinates.

        The original insideCellstrict uses four signed cross products in
        longitude/latitude. Include shared edges, then resolve ties
        deterministically. At the pole use a local spherical tangent plane.
        """
        vertices = self.vertices[candidates]
        dx = (self.lon.ravel()[vertices] - lon[..., None] + 180) % 360 - 180
        dy = self.lat.ravel()[vertices] - lat[..., None]
        near_pole = (np.abs(lat) > 89) | (np.ptp(dx, axis=-1) > 180)
        if np.any(near_pole):
            # East/north projection of the corners with the observation at origin.
            l, p = np.deg2rad(lon), np.deg2rad(lat)
            east = np.stack((-np.sin(l), np.cos(l), np.zeros_like(l)), axis=-1)
            north = np.stack((-np.sin(p)*np.cos(l), -np.sin(p)*np.sin(l), np.cos(p)), axis=-1)
            points = self.xyz[vertices]
            dx = np.where(near_pole[..., None],
                          np.sum(points * east[..., None, :], axis=-1), dx)
            dy = np.where(near_pole[..., None],
                          np.sum(points * north[..., None, :], axis=-1), dy)
        cross = dx * np.roll(dy, -1, axis=-1) - dy * np.roll(dx, -1, axis=-1)
        eps = 1e-12
        # Reject degenerate polygons even if all edge tests vanish.
        area = np.abs(cross.sum(axis=-1))
        return (((cross >= -eps).all(axis=-1) | (cross <= eps).all(axis=-1)) &
                (area > eps))

    def _choose_vertex(self, cell, xyz):
        vertices = self.vertices[cell]
        wet = self.wet.ravel()[vertices]
        if not wet.any():
            y, x = divmod(int(vertices[0]), self.nx)
            # The original contains an indexing bug in one fallback branch.
            # Implement the intended bounded two-index coastal search.
            yy, xx = np.mgrid[max(0, y-2):min(self.ny, y+3),
                              max(0, x-2):min(self.nx, x+3)]
            vertices = (yy*self.nx + xx).ravel()
            wet = self.wet.ravel()[vertices]
        if not wet.any():
            return -1
        vertices = vertices[wet]
        distance = np.sum((self.xyz[vertices] - xyz)**2, axis=-1)
        return int(vertices[np.argmin(distance)])

    def locate(self, longitude, latitude, *, chunk_size=4096):
        """Return flattened cell indices, or -1 outside the usable ocean grid."""
        lon = np.asarray(longitude, dtype=np.float64)
        lat = np.asarray(latitude, dtype=np.float64)
        if lon.shape != lat.shape:
            raise ValueError("Longitude and latitude shapes must match")
        result = np.full(lon.size, -1, dtype=np.int64)
        lo, la = lon.ravel(), lat.ravel()
        valid = np.flatnonzero(np.isfinite(lo) & np.isfinite(la) &
                               (np.abs(lo) <= 360) & (np.abs(la) <= 90))
        k = min(12, len(self.vertices))
        for start in range(0, len(valid), chunk_size):
            ids = valid[start:start+chunk_size]
            xyz = unit_vectors(lo[ids], la[ids])
            distance, candidates = self.tree.query(xyz, k=list(range(1, k+1)),
                                                   workers=self.workers)
            inside = self._contains(lo[ids, None], la[ids, None], candidates)
            # Reject distant polygons whose longitude wraps around the opposite
            # side of the globe; valid cells must be physically nearby.
            inside &= distance <= self.radius * 2
            found = inside.any(axis=1)
            chosen = candidates[np.arange(len(ids)), inside.argmax(axis=1)]
            for j in np.flatnonzero(~found):
                more = self.tree.query_ball_point(xyz[j], 2*self.radius)
                if more:
                    more = np.asarray(more, dtype=np.intp)
                    inside_more = self._contains(lo[ids[j]], la[ids[j]], more)
                    more = more[inside_more]
                    if len(more):
                        d = np.sum((self.centres[more] - xyz[j])**2, axis=1)
                        chosen[j] = more[np.argmin(d)]
                        found[j] = True
            # Vectorize the normal ocean/coastal case; only fully dry cells need
            # a local two-index search.
            indices = np.flatnonzero(found)
            vertices = self.vertices[chosen[indices]]
            wet = self.wet.ravel()[vertices]
            d = np.sum((self.xyz[vertices] - xyz[indices, None, :])**2, axis=-1)
            d[~wet] = np.inf
            has_wet = wet.any(axis=1)
            best = vertices[np.arange(len(indices)), d.argmin(axis=1)]
            result[ids[indices[has_wet]]] = best[has_wet]
            for j in indices[~has_wet]:
                result[ids[j]] = self._choose_vertex(chosen[j], xyz[j])
        return result.reshape(lon.shape)
