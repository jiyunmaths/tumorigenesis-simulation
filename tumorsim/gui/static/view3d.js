// 3D view of the crypt patch, rendered with three.js (loaded through the page's import map).
//
// World coordinates: one unit per 10 µm site. x and z are the two periodic horizontal axes,
// centred on the patch; y is height, with the epithelial surface at y = 0 and the gut lumen
// above it.
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

const INITIAL_CAPACITY = 8192;          // instances; pools grow as the population does

function decode(b64, Type) {
  const bin = atob(b64), bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  return new Type(bytes.buffer);
}

export function createView(container, S, css) {
  const [nr, ny, nx] = S.shape;
  const surface = S.surface_row;
  const toWorld = (r, y, x, out) => out.set(x - nx / 2 + 0.5, surface - r, y - ny / 2 + 0.5);

  const renderer = new THREE.WebGLRenderer({ antialias: true });
  renderer.setPixelRatio(window.devicePixelRatio || 1);
  renderer.localClippingEnabled = true;
  container.appendChild(renderer.domElement);
  renderer.domElement.style.display = "block";
  renderer.domElement.style.borderRadius = "8px";

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(40, 1, 0.5, 2000);
  const depth = S.base_row - surface;
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.target.set(0, -depth / 2, 0);
  camera.position.set(0, -depth / 2, 0).add(new THREE.Vector3(1.0, 0.45, 1.25).setLength(1.55 * depth));
  controls.enableDamping = true;
  controls.update();

  scene.add(new THREE.AmbientLight(0xffffff, 0.75));
  const sun = new THREE.DirectionalLight(0xffffff, 1.6);
  sun.position.set(40, 80, 60);
  scene.add(sun);

  // cut plane: keeps the side away from the camera's start, so the inside of the tissue
  // faces the viewer. Side-on cuts keep the whole row of cells at the cut index.
  const cut = new THREE.Plane(new THREE.Vector3(0, 0, 1), 0);
  const clipping = [cut];

  const box = new THREE.BoxGeometry(0.92, 0.92, 0.92);
  const mats = {
    normal: new THREE.MeshLambertMaterial({ transparent: true, opacity: 0.18, depthWrite: false,
                                            clippingPlanes: clipping }),
    tumour: new THREE.MeshLambertMaterial({ clippingPlanes: clipping }),
  };
  // An instanced mesh has a fixed capacity, so each pool is rebuilt (doubling) whenever a
  // frame holds more instances than it can draw: every cell is always shown.
  function pool(geometry, material) {
    const p = { geometry, material, mesh: null, capacity: 0 };
    reserve(p, INITIAL_CAPACITY);
    return p;
  }
  function reserve(p, n) {
    if (n <= p.capacity) return p.mesh;
    const capacity = Math.max(n, 2 * p.capacity);
    if (p.mesh) { scene.remove(p.mesh); p.mesh.dispose(); }
    const m = new THREE.InstancedMesh(p.geometry, p.material, capacity);
    m.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
    m.instanceColor = new THREE.InstancedBufferAttribute(new Float32Array(capacity * 3), 3);
    m.instanceColor.setUsage(THREE.DynamicDrawUsage);
    m.count = 0;
    m.userData.cellIndex = new Int32Array(capacity);
    m.frustumCulled = false;                   // instances move; the whole patch is in view anyway
    scene.add(m);
    p.mesh = m; p.capacity = capacity;
    return m;
  }
  const pools = { normal: pool(box, mats.normal), tumour: pool(box, mats.tumour) };

  // original capillaries (static)
  const caps = decode(S.capillaries, Int16Array);
  const capMesh = new THREE.InstancedMesh(new THREE.BoxGeometry(0.55, 0.55, 0.55),
    new THREE.MeshLambertMaterial({ color: css("--vessel"), clippingPlanes: clipping }), caps.length / 3);
  const m4 = new THREE.Matrix4(), v3 = new THREE.Vector3(), col = new THREE.Color();
  for (let i = 0; i < caps.length / 3; i++) {
    toWorld(caps[3 * i], caps[3 * i + 1], caps[3 * i + 2], v3);
    capMesh.setMatrixAt(i, m4.makeTranslation(v3.x, v3.y, v3.z));
  }
  scene.add(capMesh);

  const vesPool = pool(new THREE.BoxGeometry(0.62, 0.62, 0.62),
                       new THREE.MeshLambertMaterial({ clippingPlanes: clipping }));
  const imPool = pool(new THREE.OctahedronGeometry(0.55),
                      new THREE.MeshLambertMaterial({ clippingPlanes: clipping }));

  // the surface as a faint grid, for orientation
  const grid = new THREE.GridHelper(Math.max(nx, ny), Math.max(nx, ny) / 4, 0x999999, 0xcccccc);
  grid.position.y = 0.5;
  grid.material.transparent = true;
  grid.material.opacity = 0.35;
  scene.add(grid);

  // field slice drawn on the cut plane
  let sliceMesh = null;

  let cells = null, opts = {};
  const raycaster = new THREE.Raycaster();

  function resize() {
    const w = container.clientWidth, h = Math.round(w * 0.72);
    renderer.setSize(w, h);
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
  }

  function setCut(axis, index, enabled) {
    if (!enabled) { cut.normal.set(0, 0, 1); cut.constant = 1e6; return; }
    if (axis === "y") { cut.normal.set(0, 0, -1); cut.constant = index - ny / 2 + 1; }
    else if (axis === "x") { cut.normal.set(-1, 0, 0); cut.constant = index - nx / 2 + 1; }
    else { cut.normal.set(0, -1, 0); cut.constant = surface - index + 0.5; }
  }

  function drawSlice(slice, ramp, max) {
    if (sliceMesh) { scene.remove(sliceMesh); sliceMesh.geometry.dispose(); sliceMesh.material.map.dispose(); sliceMesh = null; }
    if (!slice) return;
    const vals = decode(slice.values, Float32Array);
    const { rows, cols } = slice;
    const data = new Uint8Array(rows * cols * 4);
    for (let i = 0; i < rows * cols; i++) {
      const t = Math.min(1, Math.max(0, vals[i] / max));
      for (let c = 0; c < 3; c++) data[4 * i + c] = Math.round(ramp[0][c] + (ramp[1][c] - ramp[0][c]) * t);
      data[4 * i + 3] = 235;
    }
    const tex = new THREE.DataTexture(data, cols, rows, THREE.RGBAFormat);
    tex.magFilter = THREE.NearestFilter;
    tex.needsUpdate = true;
    const geo = new THREE.PlaneGeometry(cols, rows);
    const mat = new THREE.MeshBasicMaterial({ map: tex, transparent: true, side: THREE.DoubleSide });
    sliceMesh = new THREE.Mesh(geo, mat);
    // Texture row 0 is the first grid row: the top of the tissue for side-on cuts, y = 0
    // for a horizontal cut. The slice sits on the cut face, just towards the viewer.
    sliceMesh.scale.set(1, -1, 1);
    const mid = surface - (rows - 1) / 2;
    if (slice.axis === "y") {
      sliceMesh.position.set(0, mid, slice.index - ny / 2 + 1.01);
    } else if (slice.axis === "x") {
      sliceMesh.position.set(slice.index - nx / 2 + 1.01, mid, 0);
      sliceMesh.rotation.y = -Math.PI / 2;               // texture columns run along +y
    } else {
      sliceMesh.position.set(0, surface - slice.index + 0.51, 0);
      sliceMesh.rotation.x = -Math.PI / 2;
    }
    scene.add(sliceMesh);
  }

  function update(frame, o) {
    opts = o;
    const c = frame.cells;
    cells = {
      pos: decode(c.pos, Int16Array), stage: decode(c.stage, Int8Array), phase: decode(c.phase, Int8Array),
      key: decode(c.key, Int16Array), tmb: decode(c.tmb, Int32Array), free: decode(c.free, Int8Array),
    };
    const n = cells.stage.length;
    let nTumour = 0;
    for (let i = 0; i < n; i++) nTumour += cells.stage[i] >= 1;
    const meshes = { normal: reserve(pools.normal, n - nTumour), tumour: reserve(pools.tumour, nTumour) };
    const counts = { normal: 0, tumour: 0 };
    for (let i = 0; i < n; i++) {
      const transformed = cells.stage[i] >= 1;
      const which = transformed ? "tumour" : "normal";
      if (which === "normal" && o.normal === "hidden") continue;
      const m = meshes[which], j = counts[which]++;
      toWorld(cells.pos[3 * i], cells.pos[3 * i + 1], cells.pos[3 * i + 2], v3);
      m.setMatrixAt(j, m4.makeTranslation(v3.x, v3.y, v3.z));
      const rgb = o.colourOf(cells, i);
      m.instanceColor.setXYZ(j, rgb[0] / 255, rgb[1] / 255, rgb[2] / 255);
      m.userData.cellIndex[j] = i;
    }
    for (const k of ["normal", "tumour"]) {
      meshes[k].count = counts[k];
      meshes[k].instanceMatrix.needsUpdate = true;
      meshes[k].instanceColor.needsUpdate = true;
      meshes[k].computeBoundingSphere();        // cached otherwise, so picking would miss
    }
    mats.normal.opacity = o.normal === "solid" ? 1.0 : 0.18;
    mats.normal.transparent = o.normal !== "solid";
    mats.normal.depthWrite = o.normal === "solid";

    const vp = decode(frame.vessels.pos, Int16Array), vf = decode(frame.vessels.perfused, Int8Array);
    const vesMesh = reserve(vesPool, vf.length);
    vesMesh.count = o.vessels ? vf.length : 0;
    for (let i = 0; i < vesMesh.count; i++) {
      toWorld(vp[3 * i], vp[3 * i + 1], vp[3 * i + 2], v3);
      vesMesh.setMatrixAt(i, m4.makeTranslation(v3.x, v3.y, v3.z));
      col.set(vf[i] ? "#7a0010" : "#e7a1a8");
      vesMesh.setColorAt(i, col);
    }
    vesMesh.instanceMatrix.needsUpdate = true;
    if (vesMesh.instanceColor) vesMesh.instanceColor.needsUpdate = true;

    const im = decode(frame.immune, Int16Array);
    const imMesh = reserve(imPool, im.length / 4);
    imMesh.count = o.immune ? im.length / 4 : 0;
    for (let i = 0; i < imMesh.count; i++) {
      toWorld(im[4 * i], im[4 * i + 1], im[4 * i + 2], v3);
      imMesh.setMatrixAt(i, m4.makeTranslation(v3.x, v3.y, v3.z));
      col.set(im[4 * i + 3] === 0 ? css("--t-cell") : css("--nk-cell"));
      imMesh.setColorAt(i, col);
    }
    imMesh.instanceMatrix.needsUpdate = true;
    if (imMesh.instanceColor) imMesh.instanceColor.needsUpdate = true;

    capMesh.material.color.set(css("--vessel"));
    capMesh.visible = o.vessels;
    setCut(o.axis, o.index, o.cutOn);
    drawSlice(o.showField ? frame.slice : null, o.ramp, o.rampMax);
    scene.background = new THREE.Color(css("--surface-1"));
  }

  function pick(clientX, clientY) {
    if (!cells) return null;
    const rect = renderer.domElement.getBoundingClientRect();
    const ndc = new THREE.Vector2(((clientX - rect.left) / rect.width) * 2 - 1,
                                  -((clientY - rect.top) / rect.height) * 2 + 1);
    raycaster.setFromCamera(ndc, camera);
    const targets = [pools.tumour.mesh];
    if (opts.normal === "solid") targets.push(pools.normal.mesh);
    for (const hit of raycaster.intersectObjects(targets, false)) {
      if (!clipping.every(p => p.distanceToPoint(hit.point) >= -0.5)) continue;   // clipped away
      const i = hit.object.userData.cellIndex[hit.instanceId];
      return { i, r: cells.pos[3 * i], y: cells.pos[3 * i + 1], x: cells.pos[3 * i + 2],
               stage: cells.stage[i], phase: cells.phase[i], key: cells.key[i], tmb: cells.tmb[i],
               free: cells.free[i] };
    }
    return null;
  }

  let stopped = false;
  (function loop() {
    if (stopped) return;
    controls.update();
    renderer.render(scene, camera);
    requestAnimationFrame(loop);
  })();

  resize();
  return {
    update, resize, pick, element: renderer.domElement,
    drawn: () => ({ normal: pools.normal.mesh.count, tumour: pools.tumour.mesh.count,
                    vessels: vesPool.mesh.count, immune: imPool.mesh.count }),
    dispose() { stopped = true; renderer.dispose(); container.innerHTML = ""; },
  };
}
