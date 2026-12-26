# A Robust Disk Model for Positive Area Entropy and the Elliptic Class of Symplectic Surface Maps (PC-8378)

Complete affirmative solution to OpenPhysics Commons **PC-8378** (`PC-008378`): *Baire genericity of positive area entropy for smooth surface maps with an elliptic orbit*.

## Main Result

**Answer: Yes.** We construct a nonempty $C^\infty$-open set of smooth area-preserving embeddings of the closed unit disk into the plane such that every embedding in this set possesses a compact invariant subset of the open disk with positive maximal Lyapunov exponent on a set of positive area.

Combining this robust disk model with the universality theorem of Gelfreich and Turaev (Theorem 1) and Pesin's entropy formula proves that on every compact symplectic surface $(M, \omega)$, the smooth area-preserving diffeomorphisms with positive Kolmogorov–Sinai area entropy $h_m(f) > 0$ contain an **open dense** subset (and therefore a residual $G_\delta$ set) of the open class having a nondegenerate elliptic periodic orbit.

## Exact Rational Verification

`check_8378.py` uses Python's standard library (`fractions.Fraction`, zero external dependencies) to check exact finite algebraic identities used in the sphere and disk proofs:
- Linear boundary variation and Green-kernel identities (352 exact tests).
- Fourth-derivative composition exponent bounds and contraction weights (3,584 exact tests).
- Angular profile non-degeneracy, elliptic trace variation, and 3-rotation label separation.

Run with:
```bash
python3 check_8378.py
```
Recorded output is saved in `check_output.txt`.

## Repository Contents

- `PROOF.md`: Complete self-contained 5-section proof in Markdown.
- `paper.tex`, `paper.pdf`, `paper/main.pdf`: Typeset manuscript.
- `check_8378.py`, `check_output.txt`: Exact rational algebraic verification script and output.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl`: AI-assisted derivation and verification record.
- `CITATION.cff`, `SHA256SUMS`: Citation metadata and file integrity checksums.

## Attribution

- **Contributors**: Bo Chen | University of Hong Kong | | bochencs | solver
- **AI models and settings**: GPT-6 series
