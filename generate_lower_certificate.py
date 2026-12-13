#!/usr/bin/env python3
"""Generate the exact 8-cell Bernstein PSD certificate for PC-005024 (206,602 ppm).

Uses only the Python standard library. Writes submission/certificate.json and
verifies its SHA-256 digest.
"""
from fractions import Fraction as Q
from math import gcd, lcm
import hashlib
import json
from pathlib import Path

EXPECTED_SHA256 = "2101f6fbc1b9a8c22a17d88fb7bb7e2b9d7cccceb0a09189a6fb344358045ffc"


def plus(left, right):
    return tuple(a + b for a, b in zip(left, right))


def times(scale, vec):
    return tuple(scale * val for val in vec)


def mul(left, right):
    return (
        left[0] * right[0] - left[1] * right[1],
        left[1] * right[0] + left[0] * right[1],
    )


def build_certificate():
    wave = (Q(63, 65), Q(16, 65))
    ends = [383980999, 383981001]
    terms = []
    factors = []

    for side, bnum in enumerate(ends):
        kappa = Q(4, 65) * (Q(bnum, 10**8) - 1)
        seventh = Q(9349077848571 + 858 * side, 10562500000000)
        norms = [
            seventh,
            Q(7349820, 10**7),
            Q(15706251, 10**7) - seventh,
        ] + [
            Q(val, 10**7)
            for val in (8449714, 12263688, 17429087, 22853037, 28244420)
        ]
        masses = [
            Q(val, 10000)
            for val in (660, 634, 518, 463, 609, 968, 1361, 1567)
        ]

        amp = Q(1)
        overlap = wave
        det = Q(0)
        weights = [Q(1)]
        rows = [
            [(1, 0)] + [(0, 0)] * 8,
            [wave] + [(0, 0)] * 8,
        ]

        for index, (target, corr) in enumerate(zip(norms, masses), 1):
            real = Q(126, 65) * amp - overlap[0] - corr
            imag = amp / 325 + overlap[1]
            newdet = amp * target - real**2 - imag**2
            part = corr * (kappa * amp - corr)
            tau = (newdet - det - part) / (2 * det) if det else Q(0)
            weights.append((part - det * tau**2) / amp)

            coef = times(
                1 / amp,
                plus((real, -imag), times(1 + tau, overlap)),
            )
            row = [
                plus(mul(coef, first), times(-1 - tau, other))
                for first, other in zip(*rows[:2])
            ]
            row[index] = (1, 0)
            rows.insert(0, row)

            factors.extend(
                val
                for frac in (amp, tau, det)
                for val in (frac.numerator, frac.denominator)
            )
            amp, overlap, det = target, (real, imag), newdet

        star = [
            times(65, plus(left, mul(times(-1, wave), right)))
            for left, right in zip(*rows[:2])
        ]
        gram = [
            [mul((0, -32), val) for val in row]
            for row in rows[1:-1]
        ] + [star]

        for weight, vec in zip(weights, zip(*gram)):
            denom = lcm(*(val.denominator for pair in vec for val in pair))
            terms.append((denom, weight, vec))
            factors.extend([denom, weight.denominator, weight.numerator])

    big = lcm(*(denom * weight.denominator for denom, weight, vec in terms))
    answer = []

    for denom, weight, vec in terms:
        spare = big // (denom * weight.denominator)
        integer = weight.numerator * weight.denominator
        mult = big // weight.denominator

        while True:
            take = max(
                div
                for div in [1] + [gcd(spare, val) for val in factors]
                if integer * div**2 < 10**256
            )
            if take == 1:
                break
            integer *= take**2
            mult //= take
            spare //= take

        assert mult % denom == 0 and integer > 0
        answer.append({
            "weight": integer,
            "vector": [[int(mult * val) for val in pair] for pair in vec],
        })

    return {
        "cells": 8,
        "permittivity_interval": [[end, 10**8] for end in ends],
        "bernstein": [answer[:9], answer[9:]],
    }


def main():
    cert = build_certificate()
    raw = json.dumps(cert, separators=(",", ":")).encode()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == EXPECTED_SHA256, f"Unexpected digest: {digest}"
    out = Path("submission/certificate.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(raw)
    print(f"Wrote {out} ({len(raw)} bytes, sha256={digest})")


if __name__ == "__main__":
    main()
