#!/usr/bin/env python3
"""Analyze exact regular-array counts; Python 3.11+, standard library only.

Input comes from regular_array_means.cpp. All mean permanents and their
products are exact Fractions. Decimal rounding occurs only in displayed
transcendental normalizations. No Latin square count beyond n=11 is assumed.
"""
import argparse
import csv
import math
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

PI = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628")
# McKay and Wanless, On the Number of Latin Squares, Table 1:
# https://users.monash.edu.au/~iwanless/papers/LS11AC.pdf
REDUCED_LATIN = {
    1: 1, 2: 1, 3: 1, 4: 4, 5: 56, 6: 9408,
    7: 16942080, 8: 535281401856, 9: 377597570964258816,
    10: 7580721483160132811489280,
    11: 5363937773277371298119673540771840,
}


def read_counts(path):
    counts = defaultdict(dict)
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            n, d = int(row["n"]), int(row["degree"])
            if d in counts[n]:
                raise ValueError(f"Duplicate (n,d)=({n},{d})")
            counts[n][d] = (
                int(row["regular_count"]),
                int(row["marked_complement_count"]),
            )
    return counts


def recover_means(n, rows):
    if set(rows) != set(range(n // 2 + 1)):
        raise ValueError(f"Incomplete degrees for n={n}")
    counts = {d: pair[0] for d, pair in rows.items()}
    counts.update({n-d: pair[0] for d, pair in rows.items()})
    means = {n-d: Fraction(q, total) for d, (total, q) in rows.items()}
    for d in range(1, n+1):
        if d not in means:
            means[d] = Fraction(counts[d-1], counts[d]) * means[n-d+1]
    for d in range(1, n+1):
        assert counts[d] * means[d] == counts[d-1] * means[n-d+1]
    assert means[1] == 1
    assert means[n] == math.factorial(n)
    if n >= 2:
        derangements = sum((-1)**k * math.factorial(n) // math.factorial(k)
                           for k in range(n+1))
        assert means[n-1] == derangements
    product = math.prod(means.values())
    t, k = n // 2, n - n // 2
    midpoint_product = (math.prod(means[d] for d in range(t+1, n+1))
                        * math.prod(means[d] for d in range(k+1, n+1))
                        / counts[t])
    assert product == midpoint_product
    return counts, means, product


def decimal_fraction(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


def formatted(value):
    return "" if value is None else format(value, ".18g")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", nargs="?", type=Path,
                        default=Path(__file__).with_name("regular_array_counts.tsv"))
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    output_dir = args.output_dir or args.counts.parent
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = output_dir / "comparison.tsv"
    means_path = output_dir / "exact_mean_permanents.tsv"
    products_path = output_dir / "exact_products.tsv"
    counts_by_n = read_counts(args.counts)
    with localcontext() as context:
        context.prec = 65
        c_star = (Decimal(11)/12).exp() / (2*PI).sqrt()
        with (summary_path.open("w", newline="") as summary_stream,
              means_path.open("w", newline="") as means_stream,
              products_path.open("w", newline="") as products_stream):
            summary = csv.writer(summary_stream, delimiter="\t")
            mean_writer = csv.writer(means_stream, delimiter="\t")
            product_writer = csv.writer(products_stream, delimiter="\t")
            summary.writerow(["n", "M_over_X", "L_over_M", "L_over_X",
                              "M_over_cstar_X", "n_log_M_over_cstar_X",
                              "midpoint_n_log_remainder"])
            mean_writer.writerow(["n", "degree", "numerator", "denominator"])
            product_writer.writerow(["n", "numerator", "denominator"])
            for n, rows in sorted(counts_by_n.items()):
                _, means, product = recover_means(n, rows)
                nn = Decimal(n)
                log_factorial = Decimal(math.factorial(n)).ln()
                log_x = (-nn.ln() + 2*nn*log_factorial - nn*nn*nn.ln()
                         + nn/2 * ((2*PI*nn).ln()-1))
                log_m = (Decimal(product.numerator).ln()
                         - Decimal(product.denominator).ln())
                m_over_x = (log_m-log_x).exp()
                l_over_m = l_over_x = None
                if n in REDUCED_LATIN:
                    latin = (REDUCED_LATIN[n] * math.factorial(n)
                             * math.factorial(n-1))
                    l_over_m = decimal_fraction(Fraction(latin, 1)/product)
                    l_over_x = l_over_m*m_over_x
                midpoint_remainder = None
                if n % 2 == 0:
                    # U=1 at the midpoint: the proposed order-1/n term is zero.
                    mid = decimal_fraction(means[n//2])
                    midpoint_remainder = nn*(mid.ln()-log_factorial
                                              + nn*Decimal(2).ln()-Decimal(1)/2)
                values = [n, m_over_x, l_over_m, l_over_x, m_over_x/c_star,
                          nn*(m_over_x/c_star).ln(), midpoint_remainder]
                summary.writerow([str(n)]+[formatted(x) for x in values[1:]])
                for d, mean in sorted(means.items()):
                    mean_writer.writerow([n, d, mean.numerator, mean.denominator])
                product_writer.writerow([n, product.numerator, product.denominator])
        print(f"c_star = {c_star}")
        print(f"Computed exact means and products for n=1..{max(counts_by_n)}.")
        print(summary_path.read_text(), end="")
        print(f"Exact fractions: {means_path.name}, {products_path.name}")


if __name__ == "__main__":
    main()
