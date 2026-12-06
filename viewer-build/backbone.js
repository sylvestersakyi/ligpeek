import { Vec3 } from "molstar/lib/mol-math/linear-algebra.js";
import { addSimpleCylinder } from "molstar/lib/mol-geo/geometry/mesh/builder/cylinder.js";
import { addSphere } from "molstar/lib/mol-geo/geometry/mesh/builder/sphere.js";
import { addSheet } from "molstar/lib/mol-geo/geometry/mesh/builder/sheet.js";

// Older players include atom identities and peptide bonds but no DSSP assignments.
export function legacyTrace(m) {
  const ca = new Map(), next = new Map(), incoming = new Set();
  m.sites.forEach((s, i) => { if (s.residue !== null && s.name === "CA") ca.set(s.residue, i); });
  for (const bond of m.bonds) {
    let [a, b] = bond.map(i => m.sites[i]);
    if (a.name === "N") [a, b] = [b, a];
    if (a.name !== "C" || b.name !== "N" || a.residue === b.residue ||
        !ca.has(a.residue) || !ca.has(b.residue)) continue;
    next.set(a.residue, b.residue);
    incoming.add(b.residue);
  }
  const paths = [], seen = new Set();
  for (const start of [...ca.keys()].sort((a,b) => Number(incoming.has(a)) - Number(incoming.has(b)))) {
    if (seen.has(start)) continue;
    const path = [];
    for (let r = start; ca.has(r) && !seen.has(r); r = next.get(r)) {
      seen.add(r);
      path.push([ca.get(r)]);
    }
    paths.push(path);
  }
  return paths;
}

const rod = radius => ({radiusTop: radius, radiusBottom: radius, radialSegments: 8, topCap: true, bottomCap: true});
const diff = (a,b) => Vec3.sub(Vec3.zero(), a, b);
const unit = v => Vec3.normalize(v, v);
const cross = (a,b) => Vec3.cross(Vec3.zero(), a, b);
const steps = 6;
const flat = Array(steps + 1).fill(0.14);
const broad = Array(steps + 1).fill(1.12);

function drawSegment(mesh, path, positions, colors, state, cartoon) {
  const at = i => positions[path[Math.max(0, Math.min(i, path.length-1))][0]];
  let previousSide;
  for (let i = 0; i < path.length; i++) {
    const [site, oxygen] = path[i];
    mesh.currentGroup = site;
    const ss = state[i];
    colors[site] = cartoon ? ({H:0xce8879,E:0xe0b656,C:0x8caaa5}[ss] ?? 0x8caaa5) : 0x8caaa5;
    if (path.length === 1) { addSphere(mesh, at(i), 0.23, 1); continue; }
    if (i === path.length-1) break;
    if (!cartoon) {
      addSimpleCylinder(mesh, at(i), at(i+1), rod(0.16));
      continue;
    }
    const points = [], normals = [], binormals = [];
    const curve = t => Vec3.spline(Vec3.zero(), at(i-1), at(i), at(i+1), at(i+2), t, 0.5);
    const sideA = diff(positions[oxygen], at(i));
    const sideB = diff(positions[path[i+1][1]], at(i+1));
    if (previousSide && Vec3.dot(sideA, previousSide) < 0) Vec3.negate(sideA, sideA);
    if (Vec3.dot(sideA, sideB) < 0) Vec3.negate(sideB, sideB);
    previousSide = sideB;
    let last;
    for (let j = 0; j <= steps; j++) {
      const t = j / steps, point = curve(t);
      const tangent = unit(diff(curve(Math.min(1,t+0.01)),curve(Math.max(0,t-0.01))));
      const side = Vec3.lerp(Vec3.zero(), sideA, sideB, t);
      let normal = cross(tangent, side);
      if (Vec3.magnitude(normal) < 1e-5) normal = cross(tangent, Math.abs(tangent[0]) < 0.8 ? [1,0,0] : [0,1,0]);
      unit(normal);
      points.push(...point);
      normals.push(...unit(cross(normal,tangent)));
      binormals.push(...normal);
      if (last && ss !== "H" && ss !== "E") addSimpleCylinder(mesh,last,point,rod(0.22));
      last = point;
    }
    if (ss === "H" || ss === "E") {
      const arrow = ss === "E" && (state[i+1] !== "E" || i+2 === path.length);
      addSheet(mesh, points, normals, binormals, steps, flat, broad, arrow ? 1.76 : 0,
        i === 0 || state[i-1] !== ss, i+2 === path.length || state[i+1] !== ss);
    }
  }
}

export function drawBackbone(mesh, paths, positions, colors, secondary, cartoon) {
  let offset = 0;
  for (const path of paths) {
    let begin = 0;
    for (let end = 1; end <= path.length; end++) {
      // The pocket can show independent periodic images of two adjacent residues.
      if (end < path.length && Vec3.distance(positions[path[end-1][0]],positions[path[end][0]]) < 5.0) continue;
      drawSegment(mesh,path.slice(begin,end),positions,colors,secondary.slice(offset+begin,offset+end),cartoon);
      begin=end;
    }
    offset += path.length;
  }
}
