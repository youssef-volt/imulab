"""Trajectories whose attitude is known in closed form, so a filter's error is a real error.

A filter is only testable against a truth it did not produce, so every trajectory here is analytic:
the attitude at time t is written down, the body rate is its derivative, and the specific force the
accelerometer would feel is the gravity vector turned into the body frame. No integration, no
interpolation, no drift in the reference.
"""

from __future__ import annotations

import math

from . import quat

#: standard gravity, m/s^2
G = 9.80665


def static_tilt(pitch_rad, roll_rad):
    """Held still at a tilt. The gyro reads zero and the accelerometer reads gravity."""
    q = quat.from_euler(0.0, pitch_rad, roll_rad)
    return {"name": "static tilt", "attitude": lambda t: q,
            "omega": lambda t: (0.0, 0.0, 0.0),
            "duration_s": 20.0}


def yaw_sweep(rate_rad_s=0.5, duration_s=40.0, pitch_rad=0.15, roll_rad=-0.1):
    """Turning about the body's up axis at a constant rate, held at a fixed tilt."""
    def attitude(t):
        return quat.from_euler(rate_rad_s * t, pitch_rad, roll_rad)

    return {"name": "yaw sweep", "attitude": attitude,
            "omega": lambda t: (0.0, 0.0, rate_rad_s), "duration_s": duration_s}


def tumble(amplitude_rad=0.4, period_s=4.0, duration_s=40.0):
    """Pitch and roll together, sinusoidally, which is the motion a gyro's bias actually shows on."""
    w = 2.0 * math.pi / period_s

    def attitude(t):
        return quat.from_euler(0.0, amplitude_rad * math.sin(w * t),
                               amplitude_rad * math.cos(w * t))

    def omega(t):
        # d/dt of the euler angles, mapped through the Z-Y-X rate relation
        pitch = amplitude_rad * math.sin(w * t)
        roll = amplitude_rad * math.cos(w * t)
        dpitch = amplitude_rad * w * math.cos(w * t)
        droll = -amplitude_rad * w * math.sin(w * t)
        return (droll, dpitch * math.cos(roll), -dpitch * math.sin(roll))

    return {"name": "tumble", "attitude": attitude, "omega": omega, "duration_s": duration_s}


def gravity_body(q):
    """Specific force an accelerometer at rest in attitude q measures, m/s^2."""
    return quat.rotate(quat.conjugate(q), (0.0, 0.0, G))


#: the earth's field at a mid-latitude site, uT: horizontal and vertical components. The inclination
#: is what makes a magnetometer's reading depend on the attitude the sensor is held at, and it is why
#: a heading cannot be read straight off one axis.
EARTH_FIELD_UT = (22.0, 0.0, 38.0)


def field_body(q, field=EARTH_FIELD_UT):
    """The magnetic field an ideal magnetometer measures in attitude q, uT."""
    return quat.rotate(quat.conjugate(q), field)


def linear_accel(accel_mps2=(1.0, 0.0, 0.0), duration_s=20.0, pitch_rad=0.0,
                 roll_rad=0.0):
    """Held at a fixed attitude while the platform accelerates: gravity and a share one channel.

    The Limits say the accelerometer is assumed to see gravity only and that a moving platform's
    linear acceleration lands in the same channel. This is that platform: the attitude is constant, so
    the truth is trivially known and any error the filter shows is the accelerometer being believed.
    The extra specific force is given in the earth frame and rotated into the body like gravity, which
    is what the sensor would actually measure.
    """
    q = quat.from_euler(0.0, pitch_rad, roll_rad)
    return {"name": "linear acceleration", "attitude": lambda t: q,
            "omega": lambda t: (0.0, 0.0, 0.0), "duration_s": duration_s,
            "specific_force_extra_mps2": tuple(accel_mps2)}


def apparent_tilt_deg(accel_mps2, pitch_rad=0.0, roll_rad=0.0):
    """The tilt gravity alone would explain for this specific force, degrees: atan(a_h / g)."""
    a_h = math.sqrt(sum(c * c for c in accel_mps2))
    return math.degrees(math.atan2(a_h, G))


TRAJECTORIES = {"static": static_tilt(0.2, -0.15), "yaw": yaw_sweep(),
                "tumble": tumble()}
