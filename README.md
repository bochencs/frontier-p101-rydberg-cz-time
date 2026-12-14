# A global time bound for the Rydberg CZ gate

**Frontier 101.** In the perfect-blockade model with one shared bounded drive, an exact CZ up to single-qubit phases requires $T\Omega_{\max}>38/5$. The certificate excludes equality as well as shorter durations.

Run from this directory with Python 3.9 or newer:

```sh
python3 -B verify_certificate.py
```

The checker uses only the standard library and integer arithmetic. It reads the adjacent `certificate.json`, reconstructs all 240 Bernstein coefficient inequalities, checks the phase symmetries and endpoint conditions, and requires a strictly positive separation margin. The margin exceeds $28/10000$. No optimization or pulse simulation is needed.

- `Proof.md` gives the reduction, exact SOS identities, data format and arithmetic bounds.
- `certificate.json` contains the integer mesh, monomials, storage coefficients and square factors.
- `proof_verification_output.txt` records the checker output.
- `log.md` records construction and independent checks.
- `SHA256SUMS` covers the other package files. Run `shasum -a 256 -c SHA256SUMS` to check them.
