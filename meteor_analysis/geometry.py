"""Element-sum response lookup, including the explicitly provisional active mask."""

import h5py
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from .native import array_response


class ArrayModel:
    def __init__(self, path, wavelength, n=161, extent_deg=6.0):
        with h5py.File(path) as h:
            xy = h["xy_m"][()]
            self.membership = h["membership"][()]
            self.active = h["provisional_active_mask"][()].astype(np.uint8)
            self.steering = h["receive_steering_uv"][()] if "receive_steering_uv" in h else np.zeros((10,2))
            self.extent_deg = float(h.attrs.get("response_extent_deg",extent_deg))
            n = int(h.attrs.get("response_grid_size",n))
            self.horizontal_bound_km = float(h.attrs.get("horizontal_bound_km",15.0))
        self.xy = xy - (xy.min(axis=0) + xy.max(axis=0)) / 2
        self.wavelength = wavelength
        self.axis = np.linspace(
            -np.sin(np.radians(self.extent_deg)), np.sin(np.radians(self.extent_deg)), n
        )
        u, v = np.meshgrid(self.axis, self.axis, indexing="ij")
        self.boresight_phase=np.ones(10,dtype=complex)
        if np.any(self.steering):
            for j in range(10):
                base=array_response(self.xy,self.membership[:,j:j+1],self.active,-self.steering[j:j+1],wavelength)[0,0]
                self.boresight_phase[j]=base/abs(base)
        response=self.exact(np.column_stack([u.ravel(),v.ravel()])).reshape(n,n,10)
        self.interpolator = RegularGridInterpolator(
            (self.axis, self.axis),
            response,
            bounds_error=False,
            fill_value=complex(np.nan),
        )

    def __call__(self, uv):
        return self.interpolator(uv)

    def exact(self,uv):
        if not np.any(self.steering):
            return array_response(self.xy,self.membership,self.active,uv,self.wavelength)
        # Reuse the same native element-sum kernel, with each receiver's
        # measured steering offset. Calibration retains the boresight gauge.
        return np.column_stack([
            array_response(self.xy,self.membership[:,j:j+1],self.active,np.asarray(uv)-self.steering[j],self.wavelength)[:,0]/self.boresight_phase[j]
            for j in range(10)
        ])

    def check(self, uv):
        exact = self.exact(np.asarray(uv))
        approximation = self(uv)
        use = abs(exact) > 0.05 * np.sum(self.membership * self.active[:, None], axis=0)
        return float(np.max(abs(np.angle(approximation[use] * exact[use].conj()))))
