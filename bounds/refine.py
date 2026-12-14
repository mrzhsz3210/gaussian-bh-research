"""Run one four- or five-test certificate with a denser mesh in a fresh process."""

import argparse

import curves


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("four", "five", "range"))
    args = parser.parse_args()
    curves.J = 1536
    curves.SMALL_PARTS = 32
    curves.ORDER = 6
    # The conservative degree-seven Taylor bound still applies.
    if args.task == "four":
        import check_prices
        import proof4data

        proof4data.N = 8000
        check_prices.run(bits=160)
    elif args.task == "five":
        import check_five

        check_five.main(bits=160, tol=3000)
    else:
        import check_five_range

        check_five_range.N = 8000
        check_five_range.SQUARE_PARTS = 20000
        check_five_range.main(bits=160)


if __name__ == "__main__":
    main()
