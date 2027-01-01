# On consimilarities and congruences between a matrix and its transpose

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.11768](https://hexagonmath.org/2612.11768).

In 2008 J. Vermeer asked a question about square matrices of complex numbers [1]. The paper in this repository,
[paper.tex](paper.tex), answers it and two similar questions from the same work.

## The question

For a square matrix A let conj(A) be the matrix with the complex conjugate entries, A^T the transpose, and A* the
conjugate transpose. A matrix is called Hermitian if it is equal to its conjugate transpose, and skew-Hermitian if it is
the negative of it. Look at all matrices U with

    A conj(U) = U A^T.

If U can be inverted, this says that A becomes its own transpose by a change of the basis, for maps that conjugate
numbers. Vermeer proved that there is always such a U that is Hermitian and can be inverted. Vermeer also proved that all
U are Hermitian if A can be inverted and the matrix A conj(A) is nonderogatory, which means that each of its eigenvalues
has only one eigenvector, up to a factor. The question: if A can be inverted and A conj(A) is not nonderogatory, must there
be a U that is not Hermitian?

## The answer

Yes. An example with two rows, where A conj(A) is the identity matrix:

        | 1  2i |         | -2i  1 |                             |  0  1 |
    A = |       | ,   U = |        | ,   A conj(U) = U A^T   =   |       | .
        | 0  1  |         | -1   0 |                             | -1  0 |

U is not Hermitian, because its first entry is not a real number. It is skew-Hermitian.

The paper also counts the solutions. Let n be the number of rows of A, let A be invertible, and let d be the dimension of the
space of the matrices that commute with A conj(A). Every U is the sum of a Hermitian and a skew-Hermitian solution, and

| solutions U | dimension over the real numbers |
| --- | --- |
| all | d |
| Hermitian | (d + n) / 2 |
| skew-Hermitian | (d - n) / 2 |

The number d is never smaller than n, and it is equal to n exactly if A conj(A) is nonderogatory. If A cannot be inverted, there
is always a solution that is not Hermitian.

Vermeer left open the same question for two theorems about matrices S with S A S^T = A^T and with S A S* = A^T. There the
paper shows, for invertible A: all S of the first kind satisfy S S = 1 if and only if A times the transpose of its inverse is
nonderogatory, and all S of the second kind satisfy S conj(S) = 1 if and only if A times the conjugate transpose of its inverse is
nonderogatory.

## The idea of the proof

Put B = A conj(A) and W = U A^T. Then B W = W B^T. If U is Hermitian, then W is symmetric, and if U is skew-Hermitian, then W is
the negative of its transpose. So one can count solutions W of a simpler equation, in which no conjugation occurs, and the
Jordan form of B shows how many of them are symmetric.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about half a minute. The last line has to be CONFIRMED.
For all 625 matrices with two rows and entries 0, 1, -1, i, -i, and for 40 matrices with three or four rows, the
program solves A conj(U) = U A^T with exact fractions, counts the Hermitian and the skew-Hermitian solutions, and compares
the numbers with the theorem. It also builds the matrices S of the third theorem.

    python3 second_check.py

This takes a few seconds. It shares no code with the first program and uses real matrices only: it goes through 2254 Jordan
forms with up to six rows.

That the statements hold for all matrices rests on the proofs in the paper, not on the programs.

## What was known, and what is open

- The question is on page 270 of [1], after Theorem 3.13. That the conditions in the three theorems are sufficient is proved in
  [1]. That d is the dimension of the space of all U is Proposition 3.4 there.
- For the similar equation A conj(V) = V A*, Theorem 1.4 of [1] has both directions: if A can be inverted, all V are symmetric
  if and only if A conj(A) is nonderogatory. Corollary 3.5 of [1] is the first step of our count: every solution X of
  A conj(A) X = X A^T A* is U + iU' for exactly one pair of solutions U, U' of the equation above.
- For the equation B W = W B^T, O. Taussky and H. Zassenhaus proved in 1959 that all solutions are symmetric if and only if B is
  nonderogatory [2].
- That the symmetric solutions W form a space of dimension (d+n)/2 and the skew-symmetric ones a space of dimension (d-n)/2 also
  follows from an identity of B. Kostant and S. Rallis (1971) on Lie algebras. The paper has an elementary proof.
- The proof of the third theorem uses the canonical forms of R. A. Horn and V. V. Sergeichuk [3].
- Not settled here: for which matrices A that have no inverse do all S with S A S^T = A^T satisfy S S = 1?

How the work was made is stated in the Acknowledgments of the paper.

1. J. Vermeer, [On (con)similarities and congruences between A and A*, A^T or
   conj(A)](https://doi.org/10.13001/1081-3810.1262), *Electronic Journal of Linear Algebra* 17 (2008), 258-283.
2. O. Taussky and H. Zassenhaus, [On the similarity transformation between a matrix and its
   transpose](https://doi.org/10.2140/pjm.1959.9.893), *Pacific Journal of Mathematics* 9 (1959), 893-896.
3. R. A. Horn and V. V. Sergeichuk, [Canonical forms for complex matrix congruence and
   *congruence](https://arxiv.org/abs/0709.2473), *Linear Algebra and its Applications* 416 (2006), 1010-1032.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
