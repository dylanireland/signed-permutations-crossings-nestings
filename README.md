# Signed permutations by crossings, nestings and flag weak excedances

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

<!-- paper: add the Hexagon link here -->

A signed permutation is a list of the numbers from 1 to n in any order, in which every number may also have a
minus sign. Drawn as a picture, it is a tangle of curves. In 2013 S. Corteel, M. Josuat-Vergès and J. S. Kim
found a short rule that counts signed permutations by the number of places where two curves cross [1]. They
asked whether their results can be extended to pairs of curves of which one runs inside the other. The paper in
this repository, [paper.tex](paper.tex), gives such an extension of the rule. With it, a conjecture from
H.-C. Liao's thesis of 2020 [2] can be proved in a few lines.

## Crossings and nestings

Put the points 1 to n on a line. For every place i draw a curve from the point i to the number that stands at
this place. The curve runs above the line if it goes to the right or comes back to i, and below the line if it
goes to the left. If the number has a minus sign, the curve begins below the line, goes around the left end of
the line and comes back above it. Two curves that cross are a crossing. Two curves of which one runs inside the
other are a nesting.

For example, take the list 4, -6, 3, 5, 1, -2 and name every curve by the place where it begins.

| | Pairs of curves | Number |
| --- | --- | --- |
| crossings | 1 and 4, 1 and 6, 2 and 5, 2 and 6 | 4 |
| nestings | 3 inside 1, 1 inside 2, 3 inside 2, 4 inside 2, 5 inside 6 | 5 |

The paper has a drawing of this example. It also has the exact definition, which says what happens when two
curves share a point.

## The rule

Give every signed permutation a weight: a factor q for every crossing, a factor p for every nesting, a factor yt
for every minus sign, and a factor y^2 for every place i where the number is at least i. The example has the
weight y^8 t^2 p^5 q^4. Let B_n be the sum of the weights of all signed permutations of 1, ..., n. It starts with

    B_0 = 1
    B_1 = y^2 + yt
    B_2 = (y^2 + yt) (1 + y^2 + (p + q) yt)

The paper proves that three steps lead from B_n to the next sum:

1. Multiply by 1 + yt.
2. Replace every power t^h by [h] t^(h-1), where [h] = p^(h-1) + p^(h-2) q + ... + q^(h-1).
3. Multiply by y + t.

If nestings are not counted, that is, for p = 1, this is the rule of Corteel, Josuat-Vergès and Kim. The paper
also shows that one of their symmetry theorems remains true with nestings, and that their continued fraction
has no such extension with polynomials.

## Liao's conjecture

Now count the signed permutations with plus and minus signs, where the sign depends on half the exponent of y.
Liao conjectured that almost everything cancels and that what is left can be written down: up to a factor t + 1
or t - 1, it is a polynomial that comes from the derivatives of 1/cos(x)^2, in a version with p and q. This was
known for p = 1 [3]. In the paper it follows from the rule above with y^2 = -1. There is a similar formula for
signed permutations in which no number i stands at place i. No conjecture had been made for these.

## The idea of the proof

Read the picture from right to left. At every moment some curves have been entered and not yet left. Call them
open. When one of m open curves on the same side of the line closes, each of the other m - 1 either crosses it
or contains it. Order the m curves by their right ends. If the first one closes, none crosses it, if the second
one closes, one crosses it, and so on. So the m possibilities together contribute
p^(m-1) + p^(m-2) q + ... + q^(m-1). This is the number [m] of the second step.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be
CONFIRMED. The program lists all signed permutations of up to 6 numbers, counts crossings and nestings from the
definition, and compares the sums with the formulas of the paper as polynomials in y, t, p and q.

    python3 second_check.py

This also takes a few seconds and shares no code with the first program. It draws the curves as intervals, reads
them from right to left with all possible choices, and compares the formulas at many numbers, up to n = 12. Both
programs run on GitHub after every change. They cover only small cases. That the statements hold for every n
rests on the proof, which does not use them.

## Earlier work

- S. Corteel, M. Josuat-Vergès and L. K. Williams introduced crossings of signed permutations, and A. Hamdi [4]
  introduced nestings of signed permutations and proved that the two can be exchanged.
- S. Corteel, M. Josuat-Vergès and J. S. Kim [1] proved the rule for p = 1. The picture and the way to read it
  are theirs as well. The extension to nestings is part of Problem 4 in their paper.
- S. Corteel [5] had counted permutations without signs by crossings and nestings.
- S.-P. Eu, T.-S. Fu, H.-C. Hsu and H.-C. Liao [3] proved the case p = 1 of Liao's conjecture.
- A. Hamdi's thesis (Lyon 2012) treats nestings of signed permutations too. It is not freely available, and the
  author has not seen it.

How the work was made is stated in the Acknowledgments of the paper.

## References

1. S. Corteel, M. Josuat-Vergès and J. S. Kim, [Crossings of signed permutations and q-Eulerian numbers of type
   B](https://arxiv.org/abs/1203.0154), *Journal of Combinatorics* 4 (2013), 191-228.
2. H.-C. Liao, [Signed countings of type B and D permutations and t,q-Euler
   numbers](https://arxiv.org/abs/2006.13688), master's thesis, National Taiwan Normal University, 2020.
3. S.-P. Eu, T.-S. Fu, H.-C. Hsu and H.-C. Liao, [Signed countings of types B and D permutations and t,q-Euler
   numbers](https://arxiv.org/abs/1708.05518), *Advances in Applied Mathematics* 97 (2018), 1-26.
4. A. Hamdi, [Symmetric distribution of crossings and nestings in permutations of type
   B](https://doi.org/10.37236/687), *Electronic Journal of Combinatorics* 18 (2011), P200.
5. S. Corteel, [Crossings and alignments of permutations](https://arxiv.org/abs/math/0601469), *Advances in
   Applied Mathematics* 38 (2007), 149-163.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
