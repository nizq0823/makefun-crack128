"""Factor up to 128 integers below 2**62; least CPU wins."""
# Pollard's rho with batched gcd keeps the big semiprimes affordable.
import os
from math import gcd

TRIAL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def prime_p(value):
    """Deterministic Miller-Rabin for the 64-bit range."""
    if value < 2:
        return False
    for prime in TRIAL_PRIMES:
        if value % prime == 0:
            return value == prime
    odd_part = value - 1
    twos = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= twos
    for base in MR_BASES:
        if base % value == 0:
            continue
        probe = pow(base, odd_part, value)
        if probe in (1, value - 1):
            continue
        for _ in range(twos - 1):
            probe = probe * probe % value
            if probe == value - 1:
                break
        else:
            return False
    return True


def split_factor(value):
    """Brent-style Pollard rho, accumulating differences before each gcd."""
    if value % 2 == 0:
        return 2
    increment = 1
    while True:
        hare = checkpoint = 0
        runner = 2
        span, divisor, product = 128, 1, 1
        while divisor == 1:
            checkpoint = runner
            for _ in range(span):
                runner = (runner * runner + increment) % value
            offset = 0
            while offset < span and divisor == 1:
                hare = runner
                for _ in range(min(128, span - offset)):
                    runner = (runner * runner + increment) % value
                    product = product * abs(checkpoint - runner) % value
                divisor = gcd(product, value)
                offset += 128
            span <<= 1
        if divisor == value:
            divisor = 1
            while divisor == 1:
                hare = (hare * hare + increment) % value
                divisor = gcd(abs(checkpoint - hare), value)
        if divisor != value:
            return divisor
        increment += 1


def collect(value, bag):
    pending = [value]
    while pending:
        current = pending.pop()
        if current == 1:
            continue
        if prime_p(current):
            bag.append(current)
        else:
            piece = split_factor(current)
            pending.append(piece)
            pending.append(current // piece)


def factor_line(value):
    factors = []
    for prime in TRIAL_PRIMES:
        while value % prime == 0:
            factors.append(prime)
            value //= prime
    if value > 1:
        collect(value, factors)
    factors.sort()
    return " ".join(str(item) for item in factors)


def main():
    filename = os.listdir("/input")[0]
    with open(os.path.join("/input", filename), "rb") as handle:
        tokens = handle.read().split()
    wanted = int(tokens[0])
    numbers = [int(token) for token in tokens[1:1 + wanted]]
    os.makedirs("/output", exist_ok=True)
    target = os.path.join("/output", filename[:-3] + ".out")
    with open(target, "w", encoding="utf-8") as handle:
        handle.write("\n".join(factor_line(number) for number in numbers) + "\n")


if __name__ == "__main__":
    main()
