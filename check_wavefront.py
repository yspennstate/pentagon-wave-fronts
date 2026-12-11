#!/usr/bin/env python3
"""Compare cylinder steering with specular reflections computed in the original pentagon."""

import argparse
import cmath
import math
import random

PHI = (1 + math.sqrt(5)) / 2
A, B = 1 + PHI, PHI
H = math.sin(2 * math.pi / 5)
B_HEIGHT = math.sin(math.pi / 5)
RADIUS = 1 / (2 * B_HEIGHT)
CENTER_HEIGHT = H + B_HEIGHT - RADIUS
D_FIRST = H - CENTER_HEIGHT
RATIO = B_HEIGHT / D_FIRST
CENTER = 1j * CENTER_HEIGHT
ROTATIONS = tuple(cmath.exp(2j * math.pi * k / 5) for k in range(5))
# Construct the polygon from the circumcircle, independently of the cylinder charts.
VERTICES = tuple(CENTER + 1j * RADIUS * rotation for rotation in ROTATIONS)
SIDES = tuple(
    (left, -1j * (right - left) / abs(right - left))
    for left, right in zip(VERTICES, VERTICES[1:] + VERTICES[:1])
)


def dot(a, b):
    return (a.conjugate() * b).real


def reflect_until(time, direction):
    position = CENTER
    for count in range(100_000):
        collisions = []
        for point, normal in SIDES:
            speed = dot(direction, normal)
            if speed > 1e-12:
                delay = dot(point - position, normal) / speed
                assert delay > -1e-8, (position, delay)
                collisions.append((max(0.0, delay), normal))
        delay, normal = min(collisions, key=lambda hit: hit[0])
        if time < delay - 1e-9:
            return position + time * direction, count
        position += delay * direction
        if min(abs(position - vertex) for vertex in VERTICES) < 1e-8:
            return None, count
        time -= delay
        if time <= 1e-9:
            return position, count + 1
        direction -= 2 * dot(direction, normal) * normal
    raise AssertionError('reflection limit')


def wrapped(value, period):
    return (value + period / 2) % period - period / 2


def copy_point(cylinder, phase, height):
    if cylinder == 'A':
        period = A
        half_width = (1 + (B - 1) * height / H) / 2
        plus_y, minus_y = height, height - H
    else:
        period = B
        half_width = B * (1 - height / B_HEIGHT) / 2
        plus_y, minus_y = height + H, height - H - B_HEIGHT
    x = wrapped(phase, period)
    if abs(x) <= half_width:
        return complex(x, plus_y)
    x = wrapped(phase - period / 2, period)
    return -complex(x, minus_y)


def orbit_error(point, reference):
    offset = reference - CENTER
    reflected = -offset.conjugate()
    return min(abs(point - (CENTER + rotation * v)) for rotation in ROTATIONS for v in (offset, reflected))


def direction_for(z):
    return complex(z, D_FIRST) / math.hypot(z, D_FIRST)


def seam_for(m):
    low = (m * B - (1 + RATIO) * B / 2) / (RATIO * A)
    high = ((m + 1) * B + (1 + RATIO) * B / 2) / (RATIO * A)
    n = math.floor(low) + 1
    assert low < n < high
    left = max(-B / 2, (m * B - RATIO * n * A) / (1 + RATIO))
    right = min(B / 2, ((m + 1) * B - RATIO * n * A) / (1 + RATIO))
    assert left < right
    u = (left + right) / 2
    z = n * A + u
    v = u + RATIO * z - m * B
    assert abs(u) < B / 2 and 0 < v < B
    return n, z


def cylinder_endpoint(time, cylinder, z, n, m=0):
    velocity = direction_for(z)
    if cylinder == 'B':
        return time * velocity.real - n * A, time * velocity.imag - D_FIRST
    return time * velocity.real - n * A - m * B + 0.5, time * velocity.imag - D_FIRST - B_HEIGHT


def compare_endpoint(time, cylinder, z, n, m=0):
    phase, height = cylinder_endpoint(time, cylinder, z, n, m)
    assert 0 < height < (H if cylinder == 'A' else B_HEIGHT)
    point, count = reflect_until(time, direction_for(z))
    assert point is not None, (time, cylinder, z)
    error = orbit_error(point, copy_point(cylinder, phase, height))
    assert error < 3e-7, (time, cylinder, z, error)
    return phase, height, count, error


def boundary_checks():
    assert abs(RATIO - math.sqrt(5)) < 1e-13
    assert abs((2 + RATIO) * B - RATIO * A - 1) < 1e-13
    assert max(abs(abs(right - left) - 1) for left, right in zip(VERTICES, VERTICES[1:] + VERTICES[:1])) < 1e-13
    assert reflect_until(0.25, 1 + 0j) == (CENTER + 0.25, 0)
    side_point, side_count = reflect_until(CENTER_HEIGHT, -1j)
    assert abs(side_point) < 1e-13 and side_count == 1
    assert reflect_until(RADIUS, 1j)[0] is None
    bad_first = direction_for(A + B / 2)
    assert reflect_until(D_FIRST / bad_first.imag, bad_first)[0] is None
    bad_z = (4 * B + A) / (1 + RATIO)
    assert abs(bad_z - A) < B / 2
    bad_second = direction_for(bad_z)
    assert reflect_until((D_FIRST + B_HEIGHT) / bad_second.imag, bad_second)[0] is None
    small = direction_for(A)
    first_time = (D_FIRST + B_HEIGHT / 2) / small.imag
    second_time = (D_FIRST + B_HEIGHT + H / 2) / small.imag
    _, _, first_count, first_error = compare_endpoint(first_time, 'B', A, 1)
    _, _, second_count, second_error = compare_endpoint(second_time, 'A', A, 1, math.floor(RATIO * A / B))
    print(f'first vertex radius: {RADIUS:.12f}; direct, side-at-time, and three vertex tests passed')
    print(f'n=1: B time {first_time:.9f}, {first_count} reflections, error {first_error:.3e}')
    print(f'n=1: A time {second_time:.9f}, {second_count} reflections, error {second_error:.3e}')
    _, overshoot = cylinder_endpoint(128.125, 'B', 15 * A, 15)
    assert overshoot > B_HEIGHT
    compare_endpoint(128.125, 'A', 15 * A, 15, math.floor(RATIO * 15 * A / B))
    print(f'finite-time height guard: n=15, t=128.125 gives B-height {overshoot:.12f} > {B_HEIGHT:.12f}')


def candidate(cylinder, time, target_phase, target_height, window):
    if cylinder == 'B':
        displacement = D_FIRST + target_height
        ideal = int(D_FIRST * time / (A * displacement))
        choices = ((n * A, n, 0) for n in range(ideal - window, ideal + window + 1))
        period, ceiling = B, B_HEIGHT
    else:
        displacement = D_FIRST + B_HEIGHT + target_height
        ideal = int(RATIO * D_FIRST * time / (B * displacement))
        seams = ((seam_for(m), m) for m in range(ideal - window, ideal + window + 1))
        choices = ((z, n, m) for (n, z), m in seams)
        period, ceiling = A, H
    feasible = []
    for z, n, m in choices:
        if z <= 0:
            continue
        phase, height = cylinder_endpoint(time, cylinder, z, n, m)
        if 0 < height < ceiling:
            phase_error = abs(wrapped(phase - target_phase, period))
            feasible.append((phase_error, z, n, m))
    _, z, n, m = min(feasible)
    return z, n, m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seed', type=int, required=True)
    parser.add_argument('--samples', type=int, required=True)
    parser.add_argument('--times', type=float, nargs='+', required=True)
    parser.add_argument('--window', type=int, required=True)
    args = parser.parse_args()
    print(f'seed={args.seed}; samples per time per cylinder={args.samples}; times={args.times}; winding half-window={args.window}')
    boundary_checks()
    for m in range(-500, 501):
        seam_for(m)
    print('both strict seam inequalities passed for 1001 consecutive m from -500 to 500')
    rng = random.Random(args.seed)
    for time in args.times:
        for cylinder, period, cylinder_height in (('A', A, H), ('B', B, B_HEIGHT)):
            max_error = max_phase = max_height = max_count = 0
            for _ in range(args.samples):
                target_phase = rng.random() * period
                target_height = rng.uniform(0.2, 0.8) * cylinder_height
                z, n, m = candidate(cylinder, time, target_phase, target_height, args.window)
                phase, height, count, error = compare_endpoint(time, cylinder, z, n, m)
                max_count = max(max_count, count)
                max_error = max(max_error, error)
                max_phase = max(max_phase, abs(wrapped(phase - target_phase, period)))
                max_height = max(max_height, abs(height - target_height))
            print(f't={time:.3f} cylinder={cylinder}: max reflections {max_count}; '
                  f'max folded error {max_error:.3e}; phase error {max_phase:.3e}; height error {max_height:.3e}')


if __name__ == '__main__':
    main()
