"""Exact checks for the Taylor cancellations and the negative-mass bounds.

Run this file directly for a JSON receipt. The three public checks also return
their counts to the main verifier. All comparisons use integers or fractions.
"""

import json
from fractions import Fraction
from itertools import product
from math import lcm, prod


def interpolation_inputs(k, base):
    """Construct the signed weights and their dual polynomials at k nodes."""
    nodes = [base ** (2 * i) for i in range(k)]

    # Store the coefficients of P(X) = product (X - node) in ascending order.
    polynomial = [1]
    for node in nodes:
        new_polynomial = [0] * (len(polynomial) + 1)
        for degree, coefficient in enumerate(polynomial):
            new_polynomial[degree] -= node * coefficient
            new_polynomial[degree + 1] += coefficient
        polynomial = new_polynomial

    derivatives = [
        prod(node - other for other in nodes if other != node) for node in nodes
    ]
    denominators = [
        abs(derivative) * base ** (3 * i)
        for i, derivative in enumerate(derivatives)
    ]
    scale = (-1) ** (k - 1) * lcm(*denominators)
    weights = [
        (1 if scale * derivative > 0 else -1) * base**i
        for i, derivative in enumerate(derivatives)
    ]
    multiplicities = [abs(scale) // denominator for denominator in denominators]

    def dual_value(j, weight):
        polynomial_tail = sum(
            polynomial[h] * weight ** (2 * (h - j)) for h in range(j, k + 1)
        )
        return Fraction(weight, scale) * polynomial_tail

    dual_rows = [
        [dual_value(j, weight) for weight in weights] for j in range(1, k + 1)
    ]
    for j, row in enumerate(dual_rows, start=1):
        for i in range(1, k + 1):
            pairing = sum(
                multiplicity * value * weight ** (2 * i)
                for multiplicity, value, weight in zip(multiplicities, row, weights)
            )
            assert pairing == int(i == j)

    return weights, multiplicities, dual_rows, scale


def all_jets():
    """Check every even-displacement monomial of positive degree below 2k."""
    cases = {}
    total_monomials = 0
    for k in range(1, 10):
        for base in (2, 3):
            weights, multiplicities, dual_rows, scale = interpolation_inputs(k, base)
            atoms = []
            for j in range(1, k + 1):
                # Each atom records the degree in t, its displacement parity,
                # and the coefficient at each block.
                coefficient_values = [Fraction(weight ** (2 * j)) for weight in weights]
                atoms.append((2 * j, False, coefficient_values))
                atoms.append((2 * (k - j) + 1, True, dual_rows[j - 1]))

            monomials = 0

            def visit(first, degree, odd_displacements, block_values):
                nonlocal monomials
                if degree > 0 and not odd_displacements:
                    coefficient = sum(
                        multiplicity * weight * value
                        for multiplicity, weight, value
                        in zip(multiplicities, weights, block_values)
                    )
                    assert coefficient == 0
                    monomials += 1

                # Nondecreasing indices enumerate each monomial once, with
                # repetition. An odd prefix may still acquire even parity.
                for index in range(first, len(atoms)):
                    order, is_displacement, atom_values = atoms[index]
                    if degree + order >= 2 * k:
                        continue
                    next_values = [a * b for a, b in zip(block_values, atom_values)]
                    visit(
                        index, degree + order, odd_displacements != is_displacement,
                        next_values,
                    )

            visit(0, 0, False, [Fraction(1)] * k)

            first_surviving_moment = sum(
                multiplicity * weight ** (2 * k + 1)
                for multiplicity, weight in zip(multiplicities, weights)
            )
            assert first_surviving_moment == scale
            assert scale != 0
            if k > 1:
                cubic_moment = sum(
                    multiplicity * weight**3
                    for multiplicity, weight in zip(multiplicities, weights)
                )
                assert cubic_moment == 0
                # Adding one site to the first block must break this cancellation.
                assert cubic_moment + weights[0]**3 != 0

            cases[f"k{k}-R{base}"] = monomials
            total_monomials += monomials

    return {"complete_local_nonconstant_monomials": total_monomials, "cases": cases}


def radical_sum_at_least(x, y, bound):
    """Decide sqrt(x) + sqrt(y) >= bound without rounding either square root."""
    if bound <= 0:
        return True
    gap = bound**2 - x - y
    return gap <= 0 or 4 * x * y >= gap**2


def _sample_filters(size):
    if size <= 6:
        candidates = product((-1, 0, 1, 3), repeat=size)
    else:
        # Keep the order and repetitions of this deterministic sample.
        candidates = (
            tuple((j * i**2 + 3 * i + v) % 7 - 2 for i in range(size))
            for j in range(14) for v in range(7)
        )
    filters = [coefficients for coefficients in candidates if sum(coefficients) > 0]
    if size == 5:
        filters.extend(
            [
                (1, 1, 2, 2, -2),
                (1, 1, 1, 1, -2),
                (1, 500, 500, 500, -500),
                (1, 500, 500, 500, -501),
            ]
        )
    if size in (6, 8):
        filters.append((1,) * (size - 1) + (-(size // 2),))
    return filters


def _sample_factors(size):
    factors = {
        tuple((mask >> i) & 1 for i in range(size))
        for mask in range(1, 1 << size)
    }
    for seed in range(1, 8):
        factors.add(tuple(((5 * i + seed) * i + seed) % 5 for i in range(size)))
    factors.discard((0,) * size)
    return factors


def _translation_gram(factor, mode):
    """Compute all inner products of translates directly in the finite group."""
    size = len(factor)
    translates = []
    for i in range(size):
        if mode == "cyclic":
            translate = tuple(factor[(j - i) % size] for j in range(size))
        else:
            translate = tuple(factor[j ^ i] for j in range(size))
        translates.append(translate)
    return [
        [sum(a * b for a, b in zip(left, right)) for right in translates]
        for left in translates
    ]


def finite_groups():
    """Test the mass bound and its intermediate inequalities on five finite groups."""
    branches = {
        "z<=L,v<=L": 0,
        "z>L,v<=L": 0,
        "z<=L,v>L": 0,
        "z>L,v>L": 0,
    }
    boundaries = {"z=L": 0, "v=L": 0, "lambda=L": 0}
    examples = 0
    nonnegative_filters = 0
    nonvacuous_examples = 0
    signed_nonvacuous = 0
    star_evaluations = 0
    quadratic_comparisons = 0
    complete_square_tests = 0
    flat_examples = 0
    signed_flat_examples = 0

    groups = ((4, "cyclic"), (4, "xor"), (5, "cyclic"), (6, "cyclic"), (8, "xor"))
    for size, mode in groups:
        filters = _sample_filters(size)
        for factor in _sample_factors(size):
            factor_norm_squared = sum(value**2 for value in factor)
            gram = _translation_gram(factor, mode)
            for coefficients in filters:
                # Divide the filter by total_mass and the input by its norm
                # to recover the paper's normalization. Here all Gram entries
                # and both convolution energies are integers.
                total_mass = sum(coefficients)
                positive = [max(value, 0) for value in coefficients]
                positive_mass = sum(positive)
                negative_mass = positive_mass - total_mass
                positive_sites = sum(value > 0 for value in coefficients)
                negative_sites = sum(value < 0 for value in coefficients)
                support = positive_sites + negative_sites
                max_weight = max(positive)
                diagonal = sum(weight**2 for weight in positive) * factor_norm_squared

                overlaps = [
                    sum(weight * entry for weight, entry in zip(positive, row))
                    for row in gram
                ]
                positive_energy = sum(
                    dot * weight for dot, weight in zip(overlaps, positive)
                )
                off_diagonal = positive_energy - diagonal
                energy = sum(
                    left * right * entry
                    for left, row in zip(coefficients, gram)
                    for right, entry in zip(coefficients, row)
                )
                assert energy >= 0
                assert off_diagonal >= 0

                for overlap in overlaps:
                    excess = overlap - max_weight * factor_norm_squared
                    if excess > 0:
                        assert excess**2 <= 4 * off_diagonal * factor_norm_squared
                star_evaluations += size

                # Compare z, v, and lambda with L = sqrt(5)/2 by clearing
                # positive denominators. Equality belongs to the lower branch.
                scaled_negative_mass = 4 * support * negative_mass**2
                v_threshold = 5 * positive_mass**2
                lambda_threshold = 5 * total_mass**2
                scaled_energy = 4 * support * positive_energy
                z_threshold = v_threshold * factor_norm_squared
                z_branch = "z>L" if scaled_energy > z_threshold else "z<=L"
                v_branch = "v>L" if scaled_negative_mass > v_threshold else "v<=L"
                branches[f"{z_branch},{v_branch}"] += 1
                boundaries["z=L"] += scaled_energy == z_threshold
                boundaries["v=L"] += scaled_negative_mass == v_threshold
                boundaries["lambda=L"] += scaled_negative_mass == lambda_threshold

                assert radical_sum_at_least(
                    Fraction(support * energy, factor_norm_squared),
                    Fraction(scaled_negative_mass, 5),
                    total_mass,
                )
                if scaled_negative_mass < lambda_threshold:
                    nonvacuous_examples += 1
                    signed_nonvacuous += negative_mass > 0

                # The quadratic bound uses the number of positive sites m.
                # Square its right hand side only when that side is positive.
                quadratic_rhs = total_mass - Fraction(
                    5 * positive_sites * negative_mass**2, 2 * positive_mass
                )
                if quadratic_rhs > 0:
                    quadratic_lhs = Fraction(positive_sites * energy, factor_norm_squared)
                    assert quadratic_lhs >= quadratic_rhs**2
                quadratic_comparisons += 1

                if negative_sites:
                    square_bound = Fraction(total_mass**2, positive_sites) - (
                        5 - Fraction(1, negative_sites)
                    ) * negative_mass**2
                    assert Fraction(energy, factor_norm_squared) >= square_bound
                    complete_square_tests += 1

                # In normalized variables the plateau condition is
                # 4 n (n-1) u^2 <= 1, including its endpoint.
                plateau_mass = 4 * support * (support - 1) * negative_mass**2
                if support > 1 and plateau_mass <= total_mass**2:
                    assert support * energy >= factor_norm_squared * total_mass**2
                    flat_examples += 1
                    signed_flat_examples += negative_mass > 0
                examples += 1
                nonnegative_filters += negative_mass == 0

    return {
        "examples": examples,
        "nonnegative_filters": nonnegative_filters,
        "examples_with_nonvacuous_rhs": nonvacuous_examples,
        "negative_filters_in_nonvacuous_range": signed_nonvacuous,
        "star_evaluations": star_evaluations,
        "normalized_branches": branches,
        "exact_boundary_cases": boundaries,
        "quadratic_comparisons": quadratic_comparisons,
        "complete_square_tests": complete_square_tests,
        "flat_regime_comparisons": flat_examples,
        "flat_regime_signed_filters": signed_flat_examples,
    }


def isolate_scalar_branches():
    """Check the scalar transition and the vacuous part of the lower bound."""
    identity_samples = 0
    threshold_squared = Fraction(5, 4)
    for index in range(257):
        z_squared = 1 + Fraction(index, 512)
        left = 4 * z_squared**2
        right = 25 * (z_squared - 1)
        assert left - right == (5 - 4 * z_squared) * (5 - z_squared)
        if z_squared <= threshold_squared:
            assert right <= left
        else:
            assert right > left
        identity_samples += 1

    vacuous_samples = 0
    masses = (
        Fraction(0), Fraction(1, 17), Fraction(1, 4), Fraction(1, 2),
        Fraction(99, 100), Fraction(13, 11),
    )
    for support in range(1, 1000):
        for mass in masses:
            v_squared = support * (mass / (1 + mass))**2
            if v_squared > threshold_squared:
                assert support * mass**2 > threshold_squared
                vacuous_samples += 1

    return {
        "exact_radical_identity_samples": identity_samples,
        "v>L_vacuous_samples": vacuous_samples,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    receipt = {
        "status": "passed",
        "jets": all_jets(),
        "physical_examples": finite_groups(),
        "scalar": isolate_scalar_branches(),
    }
    print(json.dumps(receipt, indent=2))
