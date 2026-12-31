// SPDX-License-Identifier: MIT
import { test } from 'node:test'
import assert from 'node:assert/strict'
import { Regional, SweepStats } from './locus.mjs'

function synthetic() {
  const rows = Array.from({ length: 12 }, (_, i) => ({
    id: 'rs' + (900000000000000 + i),
    chr: 1, pos: 100 + i, ea: 'A', oa: 'G',
    bx: i ? 0.4 : 0.8, sx: 0.1, px: i ? 6.3342e-5 : 1.2442e-15,
    by: i ? 0.2 : 0.4, sy: 0.1, py: i ? 0.0455003 : 6.3342e-5,
    afLD: 0.3
  }))
  const ld = rows.map((_, i) => rows.map((_, j) => i === j ? 1 : 0.4))
  const vector = Float64Array.from(rows.flatMap(r => [r.by, r.sy, r.py, r.afLD]))
  return { rows, ld, vector }
}

const close = (a, b) => assert.ok(Math.abs(a - b) < 1e-10, `${a} vs ${b}`)

test('The five hypothesis probabilities agree with direct enumeration', () => {
  const { rows } = synthetic()
  const bf = (b, s, w) => s / Math.hypot(s, w) *
    Math.exp(0.5 * b ** 2 * (1 / s ** 2 - 1 / (s ** 2 + w ** 2)))
  const a = rows.map(r => bf(r.bx, r.sx, 0.15))
  const b = rows.map(r => bf(r.by, r.sy, 0.2))
  const sum = arr => arr.reduce((x, y) => x + y, 0)
  const odds = [1, 1e-4 * sum(a), 1e-4 * sum(b), 0, 0]
  for (const [i, x] of a.entries()) {
    for (const [j, y] of b.entries()) {
      if (i === j) odds[4] += 1e-5 * x * y
      else odds[3] += 1e-8 * x * y
    }
  }
  const { pp, weights } = Regional.coloc(rows)
  pp.forEach((p, i) => close(p, odds[i] / sum(odds)))
  close(sum(weights), 1)
})

test('Proportional effects give the expected ratio, uncertainty and zero heterogeneity', () => {
  const { rows, ld } = synthetic()
  const r = Regional.smr(rows, ld)
  close(r.beta, 0.5)
  close(r.se, Math.sqrt(0.1 ** 2 + (0.5 * 0.1) ** 2) / 0.8)
  close(r.q, 0)
  close(r.h, 1)
  assert.equal(r.used.length, rows.length)
  rows[3].by = -0.6
  const single = Regional.smr(rows, ld)
  rows[4].by = -0.6
  const discordant = Regional.smr(rows, ld)
  assert.ok(discordant.h >= 0 && discordant.h < single.h && single.h < r.h)
  assert.ok(discordant.q > single.q && single.q > r.q)
})

test('Missing LD permits estimation but leaves HEIDI unavailable', () => {
  const { rows } = synthetic()
  const result = Regional.smr(rows)
  close(result.beta, 0.5)
  assert.equal(result.h, undefined)
  assert.match(result.why, /signed LD/)
})

test('An ineligible instrument cannot silently pass', () => {
  const { rows, ld } = synthetic()
  rows[0].px = 0.05
  assert.throws(() => SweepStats.verify({ rows, ld }), /instrument/)
})

test('Duplicate labels, invalid standard errors and asymmetric LD fail validation', () => {
  for (const change of [
    x => { x.rows[1].id = x.rows[0].id },
    x => { x.rows[1].sx = 0 },
    x => { x.ld[2][1] = -0.4 }
  ]) {
    const input = synthetic()
    change(input)
    assert.throws(() => Regional.validate(input))
  }
})

test('Missing and mismatched outcome rows preserve LD order across repeated screens', () => {
  const { rows, ld, vector } = synthetic()
  const panel = SweepStats.verify({ rows, ld })
  for (const skip of [2, 6, 6]) {
    const v = vector.slice()
    v[4 * skip] = NaN
    v[4 * 7 + 3] = 0.6
    v[4 * 8] = 0.1
    const keep = rows.map((_, i) => i).filter(i => i !== skip && i !== 7)
    const expected = Regional.smr(
      keep.map(i => ({ ...rows[i], by: v[4 * i] })),
      keep.map(i => keep.map(j => ld[i][j]))
    )
    const r = SweepStats.calc(panel, v)
    assert.equal(r.n, 10)
    close(r.h, expected.h)
    close(r.p, expected.p)
  }
  vector[0] = NaN
  assert.match(SweepStats.calc(panel, vector).why, /lead eQTL/)
  vector[4] = vector[8] = NaN
  assert.match(SweepStats.calc(panel, vector).why, /Fewer than 10/)
})

test('Bonferroni and BH honor the supplied test count and both evidence gates', () => {
  const records = [
    { p: 0.001, h: 0.01, h4: 0.8 },
    { p: 0.02, h: 0.2, h4: 0.95 },
    { p: 0.004, h: 0.009, h4: 1 },
    { p: 0.005, h: 0.5, h4: 0.79 },
    { p: 0.002, why: 'Missing LD' }
  ]
  const first = SweepStats.classify(structuredClone(records), 5, 'bf')
  const second = SweepStats.classify(structuredClone(records), 5, 'bh')
  assert.deepEqual(first.count, [3, 2, 1])
  assert.deepEqual(second.count, [4, 3, 2])
  close(second.paired[1].adj, 0.025)
  assert.equal(second.accepted.length, 2)
})
