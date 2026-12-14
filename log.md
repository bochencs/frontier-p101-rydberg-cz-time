# Construction and verification log

## Construction

The search used the two phase symmetries and the half-horizon sign condition in `Proof.md`. A semidefinite program matched the four cubic Bernstein coefficients per interval to Gram forms on the two spheres. The objective maximized the initial value, with a linear normalization of the terminal derivative to fix scale. Grading the mesh toward the initial time improved separation over uniform meshes.

The successful search used 60 intervals with knots proportional to `(i/60)^(8/5)`, 23 real storage monomials and six Gram blocks per Bernstein coefficient. The stored integer knots, not the power formula, define the proof mesh. A numerical Clarabel solve supplied candidate coefficients. Negative eigenvalues of the candidate Gram matrices were clipped before factoring. The factors were rounded at scale `10^12`, the storage at `10^24` and the times at `10^14`. Only the resulting integers enter the proof. All discrepancies between the polynomial derivative and the rounded squares are included in the exact residual calculation.

## Checks

The standard-library checker recomputed all 240 coefficient bounds, with 1,440 square-factor matrices. Its exact positive margin exceeds `28/10000`. The three invocations below produced byte-identical output, recorded in `proof_verification_output.txt`.

```sh
python3 -B verify_certificate.py
python3 -BO verify_certificate.py
python3 -BOO verify_certificate.py
```

An independent arithmetic cross-check expanded ordered Gram pairs as words in the coordinates and their conjugates. It eliminated the excited populations instead of the ground populations, using binomial expansion, and bounded each coefficient at both endpoints of a square-root enclosure of width `10^-21`. Its integrated error numerator was `65645465855758142841510257841345635698793259015571767296` against initial numerator `2311826043771940975411200000000000000000000000000000000000` on the same scale. This alternative check is not needed by the verifier.
