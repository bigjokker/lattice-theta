# A level-four zero from the 105 pencil

The following primitive odd parent has determinant 5,329. In the displayed basis the nonzero even characteristic is `a=(1,0,0,0)`, `b=(0,0,0,1)`.

```text
G_P = [[24,32,22,17],
       [32,52,29,23],
       [22,29,28,26],
       [17,23,26,29]]
```

In the notation of the index-two paper, take the 105 pencil at `(s,t)=(3/4,17/4)`. Its native members are `C=Z^4` and `F=R Z^4`. They are nonisometric and have equal theta series at every argument. The paper gives their Gram matrices, the all-degree identity and its independent finite nonisometry check. [Proposition 2.2, Theorem 3.2, and the worked example](https://doi.org/10.5281/zenodo.24702442)

The columns of the following matrix, divided by two, give a basis of the third intermediate lattice in the native space.

```text
2P = [[4,2,2,0],
      [0,2,0,1],
      [0,0,2,1],
      [0,0,0,1]]
```

In parent coordinates the sign kernel consists of vectors with even fourth coordinate. Adjoining `e1/2` gives the first member. Adjoining `e1/2+e4` gives the second. The signed theta series is their difference and therefore vanishes identically. Member nonisometry makes this a level-four zero. The parent and the sign kernel each have just two automorphisms, the identity and its negative. The parent is consequently indecomposable, since a splitting supplies the sign change on one summand. The standard-library check verifies the two basis changes and exhausts the possible isometries by bounding each image column. Run `python -I -B code/check_105_characteristic.py` from the repository root. [Checker](../code/check_105_characteristic.py)

## Exclusion of the printed Conway–Sloane family

Both members here are even of determinant `73²`. Suppose one were a member of the printed Theorem 1 family. In its generator basis its Gram would be `H=B diag(w) Bᵀ/12`, where `B=±3I+S`, `BᵀB=12I`, and the four weights are positive. Any common similarity factor is absorbed in the weights. Then `BᵀHB=12 diag(w)`. Evenness implies each `h_i=6w_i` is a positive integer. Their product is `6⁴·73²`, since `det H=∏w_i`.

The four diagonal entries of `H` are `(Σh_j+8h_i)/72`. All are even, so the differences imply `h_i≡h_j (mod 18)`. Their product is divisible by both 2 and 3, hence every `h_i` is divisible by 6. The four positive integers `w_i=h_i/6` have product `73²`. Each divides `73²` and is therefore 1 modulo 24. But the diagonal entries `(Σw_j+8w_i)/12` are then odd. This excludes even a single even member of that determinant in the printed family. The comparison concerns the four-parameter family of Theorem 1. [Conway and Sloane](https://doi.org/10.1155/S1073792892000102)
