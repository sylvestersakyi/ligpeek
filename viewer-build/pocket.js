// A Mol* shape representation of the mapped pocket. Group IDs identify simulation atoms
// or exact Stage 2 contacts; both rendering and picking use that same correspondence.
import { Canvas3D, Canvas3DContext } from "molstar/lib/mol-canvas3d/canvas3d.js";
import { resizeCanvas } from "molstar/lib/mol-canvas3d/util.js";
import { AssetManager } from "molstar/lib/mol-util/assets.js";
import { Shape, ShapeGroup } from "molstar/lib/mol-model/shape.js";
import { ShapeRepresentation } from "molstar/lib/mol-repr/shape/representation.js";
import { Mesh } from "molstar/lib/mol-geo/geometry/mesh/mesh.js";
import { MeshBuilder } from "molstar/lib/mol-geo/geometry/mesh/mesh-builder.js";
import { addSphere } from "molstar/lib/mol-geo/geometry/mesh/builder/sphere.js";
import {
  addSimpleCylinder,
  addFixedCountDashedCylinder,
} from "molstar/lib/mol-geo/geometry/mesh/builder/cylinder.js";
import { OrderedSet } from "molstar/lib/mol-data/int.js";
import { Vec3, Vec4 } from "molstar/lib/mol-math/linear-algebra.js";
import { drawBackbone, legacyTrace } from "./backbone.js";
import { VdwRadius } from "molstar/lib/mol-model/structure/model/properties/atomic/measures.js";
import { Color } from "molstar/lib/mol-util/color/index.js";

const atoms = {
  O: 0xf47d72,
  N: 0x749df9,
  S: 0xf1cd78,
  F: 0x84c6a4,
  Cl: 0x7bd99b,
  Br: 0xde967c,
  H: 0xe1e6ed,
  P: 0xf5a85b,
};
const edges = {
  "hydrogen-bond": 0x89b5ff,
  hydrophobic: 0xffc078,
  "salt-bridge": 0xff8d84,
  "pi-stacking": 0xe0a4f3,
};
const tube = (radius) => ({
  radiusTop: radius,
  radiusBottom: radius,
  radialSegments: 7,
  topCap: true,
  bottomCap: true,
});

function makeShape(ctx, data, props, old) {
  const { manifest: m, xyz, rows, atom, contact, style, paths, secondary } = data;
  const count = m.sites.length;
  const mesh = MeshBuilder.createState(Math.max(1024, count * 85), 4096, old?.geometry);
  const positions = m.sites.map((_, i) => Vec3.create(xyz[i * 3], xyz[i * 3 + 1], xyz[i * 3 + 2]));
  const selected = new Set();
  const activeProtein = new Set();
  if (atom !== null) for (let i = 0; i < count; i++) if (m.sites[i].sdf === atom) selected.add(i);
  if (contact !== null)
    for (const i of [...m.contacts[contact].ligand, ...m.contacts[contact].receptor]) selected.add(i);
  for (const row of rows) for (const i of m.contacts[row[0]].receptor) activeProtein.add(i);
  const skeletal = style === "cartoon" || style === "trace";
  const shown = m.sites.map((s, i) => !s.contextOnly && (s.element !== "H" || selected.has(i)) &&
    (!skeletal || s.residue === null || selected.has(i) || activeProtein.has(i)));
  const colors = m.sites.map((s, i) => {
    if (selected.has(i)) return s.residue === null ? 0xffef75 : 0x8fe7c9;
    if (s.residue === null) return atoms[s.element] ?? 0xffba73;
    if (activeProtein.has(i)) return atoms[s.element] ?? 0xb1c7ca;
    return s.element === "O"
      ? 0x956e72
      : s.element === "N"
        ? 0x697c9b
        : s.element === "S"
          ? 0xa7936b
          : 0x70828b;
  });
  function mean(indices) {
    const out = Vec3.zero();
    for (const i of indices) Vec3.add(out, out, positions[i]);
    return Vec3.scale(out, out, 1 / indices.length);
  }
  if (skeletal) drawBackbone(mesh, paths, positions, colors, secondary ?? "", style === "cartoon");
  for (let i = 0; i < count; i++) {
    if (!shown[i]) continue;
    const s = m.sites[i];
    mesh.currentGroup = i;
    addSphere(
      mesh,
      positions[i],
      s.residue !== null && style === "spacefill" ? VdwRadius(s.element.toUpperCase()) : selected.has(i) ? 0.44 : s.residue === null ? 0.29 : activeProtein.has(i) ? 0.25 : 0.17,
      1,
    );
  }
  for (const [a, b] of m.bonds) {
    if (!shown[a] || !shown[b] || (style === "spacefill" && m.sites[a].residue !== null)) continue;
    const middle = Vec3.scale(Vec3.zero(), Vec3.add(Vec3.zero(), positions[a], positions[b]), 0.5);
    const bondTube = tube(m.sites[a].residue === null ? 0.145 : 0.085);
    mesh.currentGroup = a;
    addSimpleCylinder(mesh, positions[a], middle, bondTube);
    mesh.currentGroup = b;
    addSimpleCylinder(mesh, middle, positions[b], bondTube);
  }
  for (const row of rows) {
    const id = row[0],
      c = m.contacts[id];
    const focused =
      contact === null
        ? atom === null || c.anchors.includes(atom) || c.hydrogen === atom
        : id === contact;
    const start = c.family === "pi-stacking" ? mean(c.ligand) : positions[c.ligand[0]];
    const end = Vec3.clone(c.family === "pi-stacking" ? mean(c.receptor) : positions[c.receptor[0]]);
    mesh.currentGroup = count + id;
    colors[count + id] = focused ? edges[c.family] : 0x68747c;
    // A small periodic cell can put two simultaneous partners in different images.
    // Draw the additional image at its measured location when that occurs.
    const shift = row[6];
    if (shift) {
      Vec3.add(end, end, shift);
      for (const i of c.receptor) {
        addSphere(mesh, Vec3.add(Vec3.zero(), positions[i], shift), 0.22, 1);
      }
    }
    if (c.family === "pi-stacking") {
      addSphere(mesh, start, 0.18, 1);
      addSphere(mesh, end, 0.18, 1);
    }
    if (Vec3.distance(start, end) > 0.001)
      addFixedCountDashedCylinder(mesh, start, end, 1, 7, true, tube(focused ? 0.089 : 0.045));
  }
  return Shape.create(
    "Ligand and receptor pocket",
    data,
    MeshBuilder.getMesh(mesh),
    (group) => Color(colors[group] ?? 0xb0babc),
    () => 1,
    (group) => {
      if (group >= count) return m.contacts[group - count].rule;
      return m.sites[group].name;
    },
  );
}

export function create(canvas, manifest, onPick) {
  const paths = manifest.backbonePaths?.length ? manifest.backbonePaths : legacyTrace(manifest);
  const manager = new AssetManager();
  const context = Canvas3DContext.fromCanvas(
    canvas,
    manager,
    { antialias: true, failIfMajorPerformanceCaveat: false },
    { resolutionMode: "auto" },
  );
  const scene = Canvas3D.create(context);
  scene.setProps({
    renderer: { backgroundColor: Color(0x000000), ambientIntensity: 0.56 },
    camera: { manualReset: true, helper: { axes: { name: "off", params: {} } } },
    cameraResetDurationMs: 0,
  });
  const representation = ShapeRepresentation(makeShape, Mesh.Utils);
  let first = true,
    home,
    disposed = false;
  const resize = () => {
    resizeCanvas(canvas, canvas.parentElement);
    scene.handleResize();
    scene.requestDraw();
  };
  const observer = new ResizeObserver(resize);
  observer.observe(canvas.parentElement);
  resize();
  const sub = scene.interaction.click.subscribe(({ current, button }) => {
    if (button !== 1 || !ShapeGroup.isLoci(current.loci) || !current.loci.groups.length) return;
    const id = OrderedSet.getAt(current.loci.groups[0].ids, 0);
    onPick(id < manifest.sites.length ? { site: id } : { contact: id - manifest.sites.length });
  });
  const ligandTag = canvas.parentElement.querySelector("#ligandPick"),
    partnerTag = canvas.parentElement.querySelector("#receptorPick");
  let tagged = [];
  function labels() {
    for (const [tag, point] of tagged) {
      const v = scene.camera.project(Vec4.zero(), point);
      const x = v[0] / canvas.width,
        y = 1 - v[1] / canvas.height;
      tag.hidden = x < 0 || x > 1 || y < 0 || y > 1 || v[2] < 0 || v[2] > 1;
      tag.style.left = x * 100 + "%";
      tag.style.top = y * 100 + "%";
    }
  }
  const afterDraw = scene.didDraw.subscribe(labels);
  function tagPoint(tag, sites, xyz, label, shift) {
    const p = Vec3.zero();
    for (const i of sites) Vec3.add(p, p, Vec3.create(xyz[i * 3], xyz[i * 3 + 1], xyz[i * 3 + 2]));
    Vec3.scale(p, p, 1 / sites.length);
    if (shift) Vec3.add(p, p, shift);
    tag.textContent = label;
    tag.hidden = false;
    tagged.push([tag, p]);
  }
  scene.animate();
  return {
    async draw(xyz, rows, atom, contact, source, style = "ball-stick", secondary) {
      if (disposed) return;
      await representation
        .createOrUpdate(
          { doubleSided: false, quality: "custom" },
          { manifest, xyz, rows, atom, contact, style, paths, secondary },
        )
        .run();
      if (first) scene.add(representation);
      scene.commit(true);
      if (first) {
        const span = Math.max(
          7,
          ...manifest.sites.flatMap((s, i) =>
            s.residue === null && s.element !== "H"
              ? [Math.hypot(...xyz.subarray(i * 3, i * 3 + 3))]
              : [],
          ),
        );
        home = () =>
          scene.camera.focus(Vec3.zero(), span + 3, 0, Vec3.create(0, 1, 0), Vec3.create(0, 0, -1));
        scene.requestCameraReset({ durationMs: 0 });
        scene.commit(true);
        home();
        first = false;
      }
      tagged = [];
      ligandTag.hidden = true;
      partnerTag.hidden = true;
      const picked = contact === null ? null : manifest.contacts[contact];
      if (picked) {
        const ring = picked.family === "pi-stacking",
          rid = manifest.residues[picked.residue];
        tagPoint(
          ligandTag,
          ring ? picked.ligand : [picked.ligand[0]],
          xyz,
          (ring ? "Ring " : "SDF ") + picked.anchors.join(", "),
        );
        tagPoint(
          partnerTag,
          ring ? picked.receptor : [picked.receptor[0]],
          xyz,
          rid.name +
            " " +
            rid.number +
            rid.icode +
            " · " +
            (ring ? "ring" : manifest.sites[picked.receptor[0]].name),
          rows.find((r) => r[0] === contact)?.[6],
        );
      } else if (atom !== null) {
        const i = manifest.sites.findIndex((s) => s.sdf === atom);
        if (i >= 0) tagPoint(ligandTag, [i], xyz, manifest.sites[i].name + " · SDF " + atom);
      }
      labels();
      scene.requestDraw();
      canvas.dataset.receptorStyle = style;
      canvas.dataset.sourceFrame = String(source);
      canvas.dataset.selectedAtom = atom ?? "";
      canvas.dataset.selectedContact = contact ?? "";
    },
    reset() {
      if (home) home();
      scene.requestDraw();
    },
    dispose() {
      disposed = true;
      observer.disconnect();
      sub.unsubscribe();
      afterDraw.unsubscribe();
      scene.remove(representation);
      representation.destroy();
      scene.dispose();
      context.dispose();
      manager.dispose();
    },
  };
}
