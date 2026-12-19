"""Quaternions, and the small amount of algebra an attitude filter needs.

A quaternion here is (w, x, y, z), unit norm, rotating a vector from the body frame to the world
frame. Every function is written out rather than taken from a library so the sign conventions are
visible in one file: y is the axis that points forward, z is up, and a positive yaw is a rotation
about z by the right-hand rule.
"""

from __future__ import annotations

import math


def identity():
    return (1.0, 0.0, 0.0, 0.0)


def multiply(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (aw * bw - ax * bx - ay * by - az * bz,
            aw * bx + ax * bw + ay * bz - az * by,
            aw * by - ax * bz + ay * bw + az * bx,
            aw * bz + ax * by - ay * bx + az * bw)


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def normalize(q):
    n = math.sqrt(sum(c * c for c in q))
    if n == 0.0:
        raise ValueError("cannot normalise a zero quaternion")
    return tuple(c / n for c in q)


def from_axis_angle(axis, angle_rad):
    n = math.sqrt(sum(c * c for c in axis))
    if n == 0.0:
        return identity()
    s = math.sin(0.5 * angle_rad) / n
    return (math.cos(0.5 * angle_rad), axis[0] * s, axis[1] * s, axis[2] * s)


def from_euler(yaw, pitch, roll):
    """Z-Y-X: yaw about z, then pitch about y, then roll about x."""
    return normalize(multiply(from_axis_angle((0.0, 0.0, 1.0), yaw),
                              multiply(from_axis_angle((0.0, 1.0, 0.0), pitch),
                                       from_axis_angle((1.0, 0.0, 0.0), roll))))


def rotate(q, v):
    """Rotate a body-frame vector into the world frame."""
    w, x, y, z = q
    vx, vy, vz = v
    # t = 2 q_vec x v, then v' = v + w t + q_vec x t
    tx = 2.0 * (y * vz - z * vy)
    ty = 2.0 * (z * vx - x * vz)
    tz = 2.0 * (x * vy - y * vx)
    return (vx + w * tx + (y * tz - z * ty),
            vy + w * ty + (z * tx - x * tz),
            vz + w * tz + (x * ty - y * tx))


def angle_between_deg(a, b):
    """The rotation angle between two attitudes, degrees. Sign-blind, which is what an error is."""
    d = abs(sum(x * y for x, y in zip(normalize(a), normalize(b))))
    return math.degrees(2.0 * math.acos(min(1.0, d)))


def integrate_body_rate(q, omega, dt):
    """Advance an attitude by a body-frame rate held constant over the step."""
    rate = math.sqrt(sum(c * c for c in omega))
    if rate == 0.0:
        return q
    dq = from_axis_angle(omega, rate * dt)
    return normalize(multiply(q, dq))
