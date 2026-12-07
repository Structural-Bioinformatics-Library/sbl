import * as THREE from 'https://unpkg.com/three@0.161.0/build/three.module.js';
import { OrbitControls } from 'https://unpkg.com/three@0.161.0/examples/jsm/controls/OrbitControls.js';

async function loadJSON(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`Failed to load ${url}: ${res.status}`);
  return await res.json();
}

function meshMatFromSpec(spec) {
  const color = new THREE.Color(spec?.color ?? '#4DA3FF');
  const opacity = spec?.opacity ?? 1.0;
  const wireframe = !!spec?.wireframe;
  return new THREE.MeshStandardMaterial({
    color,
    opacity,
    wireframe,
    transparent: opacity < 1.0,
    // When semi-transparent, disable depthWrite to avoid order-dependent artifacts
    depthWrite: opacity >= 1.0,
    // Enforce flat shading for facets
    flatShading: true,
  });
}

function lineMatFromSpec(spec) {
  const color = new THREE.Color(spec?.color ?? '#FF7F50');
  return new THREE.LineBasicMaterial({ color, transparent: !!spec?.opacity, opacity: spec?.opacity ?? 1.0 });
}

function addNodes(scene, nodes, mats) {
  if (!nodes?.positions?.length) return;
  const positions = nodes.positions;
  const count = positions.length / 3;
  const radius = nodes.radius ?? 0.3;

  const geom = new THREE.SphereGeometry(radius, 16, 12);
  const matSpec = mats[nodes.material || 'default'] ?? {};
  const mat = meshMatFromSpec(matSpec);
  const mesh = new THREE.InstancedMesh(geom, mat, count);

  const m = new THREE.Matrix4();
  for (let i = 0; i < count; i++) {
    m.setPosition(positions[3*i], positions[3*i+1], positions[3*i+2]);
    mesh.setMatrixAt(i, m);
  }
  mesh.instanceMatrix.needsUpdate = true;
  scene.add(mesh);
}

function addEdges(scene, edges, positions, mats) {
  if (!edges?.indices?.length || !positions?.length) return;
  const idx = edges.indices;
  const geom = new THREE.BufferGeometry();

  const verts = new Float32Array(idx.length * 3);
  for (let e = 0; e < idx.length / 2; e++) {
    const i = idx[2*e], j = idx[2*e+1];
    verts[6*e+0] = positions[3*i+0];
    verts[6*e+1] = positions[3*i+1];
    verts[6*e+2] = positions[3*i+2];
    verts[6*e+3] = positions[3*j+0];
    verts[6*e+4] = positions[3*j+1];
    verts[6*e+5] = positions[3*j+2];
  }
  geom.setAttribute('position', new THREE.BufferAttribute(verts, 3));

  const matSpec = mats[edges.material || 'wire'] ?? {};
  const mat = lineMatFromSpec(matSpec);
  const lines = new THREE.LineSegments(geom, mat);
  scene.add(lines);
}

function addTriangles(scene, faces, positions, mats) {
  if (!faces?.indices?.length || !positions?.length) return;
  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.BufferAttribute(new Float32Array(positions), 3));
  geom.setIndex(faces.indices);
  geom.computeVertexNormals();

  const matSpec = mats[faces.material || 'default'] ?? {};
  const mat = meshMatFromSpec(matSpec);
  // Some datasets may have inconsistent winding; render both sides to avoid visual holes
  mat.side = THREE.DoubleSide;
  const mesh = new THREE.Mesh(geom, mat);
  scene.add(mesh);
}

function applyTransforms(root, tf) {
  if (!tf) return;
  if (Array.isArray(tf.scale)) root.scale.set(...tf.scale);
  if (Array.isArray(tf.translate)) root.position.set(...tf.translate);
  if (Array.isArray(tf.rotateEuler)) root.rotation.set(...tf.rotateEuler);
}

function addAxesGrid(scene, opts) {
  if (opts?.axes?.enabled) scene.add(new THREE.AxesHelper(opts.axes.size ?? 1));
  if (opts?.grid?.enabled) scene.add(new THREE.GridHelper(opts.grid.size ?? 100, opts.grid.divisions ?? 100));
}

async function main() {
  const canvas = document.getElementById('c');
  const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
  renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(50, 1, 0.01, 10000);
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;

  const json = await loadJSON('./1.json').catch(() => null);
  if (json?.scene?.background) {
    scene.background = new THREE.Color(json.scene.background);
  } else {
    // Default to a light background if none specified in 1.json
    scene.background = new THREE.Color('#f5f5f5');
  }

  const root = new THREE.Group();
  scene.add(root);

  const matSpecs = json?.scene?.materials || { default: { color: '#4DA3FF', opacity: 1.0 } };

  addAxesGrid(scene, json?.scene);

  // Lights
  scene.add(new THREE.AmbientLight(0xffffff, 0.6));
  const dir = new THREE.DirectionalLight(0xffffff, 0.6);
  dir.position.set(1, 1, 1);
  scene.add(dir);

  // Geometry
  const positions = json?.scene?.nodes?.positions || [];
  addNodes(root, json?.scene?.nodes, matSpecs);
  addEdges(root, json?.scene?.edges, positions, matSpecs);
  addTriangles(root, json?.scene?.triangles, positions, matSpecs);
  // TODO: tets (wireframe/face extraction) if json.scene?.tets provided

  applyTransforms(root, json?.scene?.transforms);

  // Camera
  const cam = json?.scene?.camera || {};
  camera.position.set(...(cam.position ?? [10, 10, 10]));
  controls.target.set(...(cam.target ?? [0, 0, 0]));
  camera.fov = cam.fov ?? 50;
  camera.updateProjectionMatrix();

  function resize() {
    const parent = renderer.domElement.parentElement || document.body;
    const w = parent.clientWidth, h = parent.clientHeight;
    renderer.setSize(w, h, false);
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
  }
  window.addEventListener('resize', resize);
  resize();

  function animate() {
    controls.update();
    renderer.render(scene, camera);
    requestAnimationFrame(animate);
  }
  animate();
}

main().catch(err => console.error(err));
