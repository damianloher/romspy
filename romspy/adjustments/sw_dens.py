"""UNESCO 1983 (EOS-80) seawater density functions.

Python/NumPy port of the supplied MATLAB functions:
    sw_dens, sw_dens0, sw_seck, sw_smow

Inputs may be scalars or NumPy-compatible arrays. Salinity S and temperature T
must have identical shapes. Pressure P may be a scalar, a row/column vector
matching one dimension of a 2-D S/T array, or an array with the same shape.

Units follow the original MATLAB code:
    S: practical salinity (PSS-78)
    T: degrees C (IPTS-68)
    P: dbar
    density: kg/m^3
    secant bulk modulus: bars
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

FloatArray = NDArray[np.float64]


def _float_array(value: ArrayLike, name: str) -> FloatArray:
    """Convert input to a floating-point NumPy array without reshaping it."""
    try:
        return np.asarray(value, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise TypeError(f"{name} must be convertible to a numeric array") from exc


def _check_st_shapes(S: FloatArray, T: FloatArray, caller: str) -> None:
    if S.shape != T.shape:
        raise ValueError(f"{caller}: S and T must have the same dimensions")


def _pressure_for_shape(P: FloatArray, target_shape: tuple[int, ...]) -> FloatArray:
    """Apply the pressure-shape rules used by the original MATLAB routines."""
    if P.ndim == 0:
        return P

    # Convenient 1-D equivalents of MATLAB row/column vectors.
    if len(target_shape) == 1:
        if P.shape == target_shape:
            return P
        raise ValueError("P has wrong dimensions")

    if len(target_shape) == 2:
        rows, cols = target_shape
        if P.shape == (1, 1):
            return P
        if P.shape == (1, cols):  # row vector: repeat down rows
            return P
        if P.shape == (rows, 1):  # column vector: repeat across columns
            return P
        if P.shape == target_shape:
            return P
        raise ValueError("P has wrong dimensions")

    # For higher-dimensional arrays, accept scalar or exact shape only.
    if P.shape == target_shape:
        return P
    raise ValueError("P has wrong dimensions")


def sw_smow(T: ArrayLike) -> FloatArray:
    """Density of standard mean ocean water (pure water), in kg/m^3."""
    T_arr = _float_array(T, "T")

    a0 = 999.842594
    a1 = 6.793952e-2
    a2 = -9.095290e-3
    a3 = 1.001685e-4
    a4 = -1.120083e-6
    a5 = 6.536332e-9

    # Horner form of the UNESCO 1983 polynomial.
    return a0 + (a1 + (a2 + (a3 + (a4 + a5 * T_arr) * T_arr) * T_arr) * T_arr) * T_arr


def sw_dens0(S: ArrayLike, T: ArrayLike) -> FloatArray:
    """Seawater density at atmospheric pressure, in kg/m^3."""
    S_arr = _float_array(S, "S")
    T_arr = _float_array(T, "T")
    _check_st_shapes(S_arr, T_arr, "sw_dens0")

    b0 = 8.24493e-1
    b1 = -4.0899e-3
    b2 = 7.6438e-5
    b3 = -8.2467e-7
    b4 = 5.3875e-9

    c0 = -5.72466e-3
    c1 = 1.0227e-4
    c2 = -1.6546e-6

    d0 = 4.8314e-4

    return (
        sw_smow(T_arr)
        + (b0 + (b1 + (b2 + (b3 + b4 * T_arr) * T_arr) * T_arr) * T_arr) * S_arr
        + (c0 + (c1 + c2 * T_arr) * T_arr) * S_arr * np.sqrt(S_arr)
        + d0 * S_arr**2
    )


def sw_seck(S: ArrayLike, T: ArrayLike, P: ArrayLike) -> FloatArray:
    """Secant bulk modulus of seawater, in bars."""
    S_arr = _float_array(S, "S")
    T_arr = _float_array(T, "T")
    P_arr = _float_array(P, "P")
    _check_st_shapes(S_arr, T_arr, "sw_seck")
    P_arr = _pressure_for_shape(P_arr, S_arr.shape)

    # Expand pressure explicitly for MATLAB-compatible row/column behavior.
    if P_arr.ndim == 0:
        P_arr = np.broadcast_to(P_arr, S_arr.shape)
    elif S_arr.ndim == 2 and P_arr.shape == (1, 1):
        P_arr = np.broadcast_to(P_arr, S_arr.shape)
    elif S_arr.ndim == 2 and P_arr.shape == (1, S_arr.shape[1]):
        P_arr = np.broadcast_to(P_arr, S_arr.shape)
    elif S_arr.ndim == 2 and P_arr.shape == (S_arr.shape[0], 1):
        P_arr = np.broadcast_to(P_arr, S_arr.shape)

    # Convert dbar to bars/atmospheric pressure units, as in MATLAB.
    P_atm = P_arr / 10.0

    # Pure-water secant bulk modulus at atmospheric pressure (UNESCO eq. 19).
    h3 = -5.77905e-7
    h2 = 1.16092e-4
    h1 = 1.43713e-3
    h0 = 3.239908
    AW = h0 + (h1 + (h2 + h3 * T_arr) * T_arr) * T_arr

    k2 = 5.2787e-8
    k1 = -6.12293e-6
    k0 = 8.50935e-5
    BW = k0 + (k1 + k2 * T_arr) * T_arr

    e4 = -5.155288e-5
    e3 = 1.360477e-2
    e2 = -2.327105
    e1 = 148.4206
    e0 = 19652.21
    KW = e0 + (e1 + (e2 + (e3 + e4 * T_arr) * T_arr) * T_arr) * T_arr

    # Seawater terms at atmospheric pressure (UNESCO eqs. 16–18).
    j0 = 1.91075e-4
    i2 = -1.6078e-6
    i1 = -1.0981e-5
    i0 = 2.2838e-3
    SR = np.sqrt(S_arr)
    A = AW + (i0 + (i1 + i2 * T_arr) * T_arr + j0 * SR) * S_arr

    m2 = 9.1697e-10
    m1 = 2.0816e-8
    m0 = -9.9348e-7
    B = BW + (m0 + (m1 + m2 * T_arr) * T_arr) * S_arr

    f3 = -6.1670e-5
    f2 = 1.09987e-2
    f1 = -0.603459
    f0 = 54.6746
    g2 = -5.3009e-4
    g1 = 1.6483e-2
    g0 = 7.944e-2
    K0 = KW + (
        f0 + (f1 + (f2 + f3 * T_arr) * T_arr) * T_arr
        + (g0 + (g1 + g2 * T_arr) * T_arr) * SR
    ) * S_arr

    return K0 + (A + B * P_atm) * P_atm


def sw_dens(S: ArrayLike, T: ArrayLike, P: ArrayLike) -> FloatArray:
    """Density of seawater at pressure P, in kg/m^3."""
    S_arr = _float_array(S, "S")
    T_arr = _float_array(T, "T")
    P_arr = _float_array(P, "P")
    _check_st_shapes(S_arr, T_arr, "sw_dens")
    P_arr = _pressure_for_shape(P_arr, S_arr.shape)

    # Match the MATLAB pressure expansion rules before calling sw_seck.
    if P_arr.ndim == 0:
        P_full = np.broadcast_to(P_arr, S_arr.shape)
    elif S_arr.ndim == 2 and P_arr.shape == (1, 1):
        P_full = np.broadcast_to(P_arr, S_arr.shape)
    elif S_arr.ndim == 2 and P_arr.shape == (1, S_arr.shape[1]):
        P_full = np.broadcast_to(P_arr, S_arr.shape)
    elif S_arr.ndim == 2 and P_arr.shape == (S_arr.shape[0], 1):
        P_full = np.broadcast_to(P_arr, S_arr.shape)
    else:
        P_full = P_arr

    dens_p0 = sw_dens0(S_arr, T_arr)
    K = sw_seck(S_arr, T_arr, P_full)
    return dens_p0 / (1.0 - (P_full / 10.0) / K)
