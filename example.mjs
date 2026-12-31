// SPDX-License-Identifier: MIT
// Entirely synthetic. The rs-shaped labels exist only to exercise input validation.
import { Regional, SweepStats } from './locus.mjs'

const size = 12
const rows = Array.from({ length: size }, (_, i) => ({
  id: 'rs' + (900000000000000 + i),
  chr: 1,
  pos: 1000 + i * 10,
  ea: 'A',
  oa: 'C',
  bx: i === 0 ? 0.8 : 0.4,
  sx: 0.1,
  px: i === 0 ? 1.2442e-15 : 6.3342e-5,
  by: i === 0 ? 0.4 : 0.2,
  sy: 0.1,
  py: i === 0 ? 6.3342e-5 : 0.0455003,
  afLD: 0.3
}))
const ld = rows.map((_, i) => rows.map((_, j) => i === j ? 1 : 0.4))

Regional.validate({ rows, ld })
const panel = SweepStats.verify({ rows, ld })
const outcome = Float64Array.from(rows.flatMap(r => [r.by, r.sy, r.py, r.afLD]))
const result = SweepStats.calc(panel, outcome)
console.log(JSON.stringify(result, null, 2))
