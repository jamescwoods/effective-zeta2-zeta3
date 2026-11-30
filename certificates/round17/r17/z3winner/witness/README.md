# Concrete prime witnesses for every Farey-40 chamber

The first two columns of the native certificate give the open interval containing the fractional part of n/p. For periods 0, 1 and 2 the tables here give an integer n and prime p inside every such interval. The 1,454 eligible cases satisfy p>40, p²>40n, p∤n and p≤25n. The maximum n is 664 and the maximum p is 227. All 1,454 examples saturate their certified exponent g. For the 16 remaining intervals in period zero only primes p>25n occur. The exterior file exhibits Q nonzero modulo p on each.

The normalized row Q ζ(3)−P contains the factorial (19n)!(20n)!/((13n)!)³. The last two columns of witnesses.tsv are p³Q/p^g and 2p³P/p^g modulo p³. The common factor in the Diophantine theorem is 6·lcm(1,…,25n)³. At a listed prime its remaining prime-free factor and 2 are units. Thus a nonzero last-column or penultimate-column entry modulo p certifies the exact gcd valuation. This rules out increasing that whole open cell's exponent by any uniform integer on the respective period, including the possibility of using a different mate for the same row. It does not rule out a finer partition, a gain confined to other periods, or an estimate that discards finitely many initial indices.

The local program strips p factors from factorials before modular multiplication. It computes the harmonic numbers scaled termwise by p, p² and p³ and checks the simple residues sum to zero. The independent GMP program constructs the entire rational row by advancing the positive absolute Laurent coefficient from one integer pole to the next. Multiplication by the exact lcm of 1,…,40n clears its three harmonic arrays. It then compares the resulting whole-row numerator to both stored congruences, without using the local factorial tables.

```sh
python witness.py
c++ -O3 -std=c++17 exact_rows.cpp -lgmpxx -lgmp -o /tmp/r17fullrow
/tmp/r17fullrow witnesses.tsv
```

The optional `python witness.py --build` generates both files deterministically from the exact cell table and trial primes, selecting the first saturating example.
