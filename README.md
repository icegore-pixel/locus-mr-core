# Locus MR Core

Locus MR Core is a standalone JavaScript module for exploring aligned genetic summary statistics. It extracts the regional analysis and outcome screening routines from the Locus web application. Use it to calculate a lead-variant ratio estimate, check heterogeneity using signed linkage disequilibrium (LD), and compare evidence for shared and distinct association signals.

The module runs locally in Node.js and modern browsers. It has no dependencies, network requests or bundled datasets. The example and tests use artificial numbers and generated labels.

## Try it

With Node.js 20 or newer, run these commands from the directory containing the four files.

```sh
node example.mjs
node --test locus.test.mjs
```

The synthetic example uses twelve variants with perfectly proportional effects. Expect a ratio of 0.5, a heterogeneity P value of 1 and a shared-signal posterior near 0.964. These values are a numerical check only.

For a browser app, import the module from a local web server inside a module script. The same import works in Node.

```js
import { Regional, SweepStats } from './locus.mjs'

export function analyze(rows, ld) {
  Regional.validate({ rows, ld })
  const effect = Regional.smr(rows, ld)
  const { pp, weights } = Regional.coloc(rows)
  return { effect, pp, weights }
}
```

## Prepare inputs

Supply 10–3,500 aligned variants on one autosome for the regional analysis. Before running the code, harmonize alleles, coordinate builds and LD orientation. The caller must ensure that the reference population is appropriate and the LD matrix is a valid correlation matrix.

| Input | Meaning |
| --- | --- |
| `id`, `chr`, `pos` | Unique rs-shaped label, autosome number and positive integer position |
| `ea`, `oa` | Effect and other allele, each a different uppercase DNA base |
| `bx`, `sx`, `px` | Exposure effect estimate, positive standard error and P value |
| `by`, `sy`, `py` | Outcome effect estimate, positive standard error and P value |
| `ld` | Optional square matrix of signed correlations in row order with unit diagonal |
| `afLD` | Reference effect-allele frequency for multi-outcome screening |

## Interpret outputs

- `Regional.validate({ rows, ld })` checks input shape and numeric ranges. It throws on invalid rows or an asymmetric LD matrix.
- `Regional.smr(rows, ld)` selects the largest absolute exposure Z score. Both the supplied and computed lead P values must be below 5 × 10⁻⁸. The result may contain the zero-based lead index `top`, effect `beta`, standard error `se`, association P value `p`, heterogeneity P value `h` and selected row indices `used`. Check `why` for missing results. Without LD, a ratio estimate can still be available.
- `Regional.coloc(rows, p12 = 1e-5, sd = 1)` returns `pp` for five hypotheses in order (neither, exposure only, outcome only, distinct signals, shared signal). The variant weights are conditional on a shared signal. The single-signal approximation uses per-trait priors of 0.0001 and prior effect standard deviations of 0.15 × sd and 0.2.

## Screen multiple outcomes

Prepare a panel once with `SweepStats.verify({ rows, ld })`. The panel needs signed LD and 10–2,000 rows ordered by position, including `afLD`. Pass each outcome to `SweepStats.calc(panel, vector)` as a Float64Array with one tuple per variant in the same order. Each tuple contains the effect, standard error, P value and effect-allele frequency. Use NaN for a missing tuple field. Frequencies must fall between 0.01 and 0.99, and differ from the reference by at most 0.1.

Reuse the verified panel without changing its rows or LD. It caches a filtered LD matrix. Inspect `why` and `colocHold` on individual results before interpreting a screen.

`SweepStats.classify(records, m, method)` annotates records in place. Supply fresh results and set `m` to the full number of planned tests, including missing outcomes. The default method is Bonferroni (`'bf'`). Use `'bh'` for Benjamini–Hochberg adjustment among paired results using the supplied total. The combined flag requires adjusted association P < 0.05, heterogeneity P ≥ 0.01 and shared-signal posterior ≥ 0.8. A missing test cannot satisfy all three checks.

## Scope

These routines support exploratory research. The example assumes compatible effect scales. The heterogeneity calculation uses approximations and LD pruning. The tests check selected numerical and input-handling properties only. Validate results against an independent implementation before drawing scientific conclusions. Passing a screen does not establish causality, rule out horizontal pleiotropy or support a clinical decision.

## License

MIT License

Copyright (c) 2026 Locus MR Core contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
