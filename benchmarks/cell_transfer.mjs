// Independent determinant and affine centroid check through the installed CLI.
import {spawnSync} from 'node:child_process'
import {mkdtempSync, writeFileSync} from 'node:fs'
import {tmpdir} from 'node:os'
import {join} from 'node:path'
import assert from 'node:assert/strict'

const dir = mkdtempSync(join(tmpdir(), 'cells-'))
const nodes_m = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
const mesh = {frame:'lab', nodes_m, tetrahedra:[[0,1,2,3]]}
const source = {mesh, name:'heat', unit:'W/m3', location:'nodes', values:[0,12,0,0]}
const target = {...mesh, nodes_m:[...nodes_m,[0.5,0,0]], tetrahedra:[[0,4,2,3],[4,1,2,3]]}
const save = (name, data) => {
  const path = join(dir,name)
  writeFileSync(path, JSON.stringify(data))
  return path
}
const run = spawnSync('python', ['-m','os_physics.field_store',save('field.json',source),
                                '--transfer-cells',save('target.json',target)], {encoding:'utf8'})
assert.equal(run.status,0,run.stderr)
const out = JSON.parse(run.stdout)
assert.deepEqual(out.incomplete_source,[])
assert.deepEqual(out.incomplete_target,[])
let total = 0
for (const [i,cell] of target.tetrahedra.entries()) {
  const points = cell.map(k => target.nodes_m[k])
  const [a,b,c] = points.slice(1).map(p => p.map((x,k) => x-points[0][k]))
  const volume = Math.abs(a[0]*(b[1]*c[2]-b[2]*c[1]) +
                          a[1]*(b[2]*c[0]-b[0]*c[2]) +
                          a[2]*(b[0]*c[1]-b[1]*c[0]))/6
  const mean = points.reduce((s,p) => s+12*p[0],0)/4
  assert.ok(Math.abs(mean-out.values[i]) < 1e-12)
  total += volume*mean
}
assert.ok(Math.abs(total-out.overlap_integral) < 1e-12)
console.log({dir, total_W:total, averages:out.values})
