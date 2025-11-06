import { safeFetch } from './utils';
import { StageFacade } from '../core/StageFacade';

export class GraphicsService {
  private graphicsComponent: any = null;
  private graphicsRepr: any = null;
  private data: any = null;
  private enabled = { cylinders: true, triangles: true, texts: true };
  private textSize = 18; // pixel-like size; converted to buffer size by /2
  private opacity = 1.0;
  private overrideColors: { cylinders?: string; triangles?: string; texts?: string } = {};

  constructor(private stage: StageFacade) {}

  async loadOverlaysFromView(path = '1.json'): Promise<number> {
    const data = await safeFetch(path);
    if (!data) return 0;
    try {
      this.data = data;
      this.rebuildShape();
      const c = Array.isArray(data.cylinders) ? data.cylinders.length : 0;
      const t = Array.isArray(data.triangles) ? data.triangles.length : 0;
      const x = Array.isArray(data.texts) ? data.texts.length : 0;
      return c + t + x;
    } catch (e) {
      console.warn('Failed to load overlays from view', e);
      return 0;
    }
  }

  async reload(path = '1.json'): Promise<number> {
    this.clear();
    return this.loadOverlaysFromView(path);
  }

  clear() {
    if (this.graphicsComponent) {
      try { this.graphicsComponent.stage.removeComponent(this.graphicsComponent); } catch {}
      this.graphicsComponent = null;
      this.graphicsRepr = null;
    }
  }

  setVisibility(visible: boolean) {
    try { if (this.graphicsComponent) this.graphicsComponent.setVisibility(visible); } catch {}
  }

  setOpacity(opacity: number) {
    try {
      this.opacity = Math.max(0, Math.min(1, opacity));
      if (this.graphicsRepr) this.graphicsRepr.setParameters({ opacity: this.opacity });
    } catch {}
  }

  applyStyle(opts: { colorHex?: string; colorCylHex?: string; colorTriHex?: string; colorTextHex?: string; opacity?: number; visible?: boolean; textSize?: number; enabled?: Partial<{cylinders: boolean; triangles: boolean; texts: boolean}> }) {
    const { colorHex, colorCylHex, colorTriHex, colorTextHex, opacity, visible, textSize, enabled } = opts || {};
    if (enabled) {
      this.enabled = { ...this.enabled, ...enabled };
    }
    if (typeof textSize === 'number' && !Number.isNaN(textSize)) {
      this.textSize = Math.max(1, textSize);
    }
    if (typeof colorCylHex === 'string') this.overrideColors.cylinders = colorCylHex;
    if (typeof colorTriHex === 'string') this.overrideColors.triangles = colorTriHex;
    if (typeof colorTextHex === 'string') this.overrideColors.texts = colorTextHex;
    // Rebuild if color override provided or enabled-types/textSize changed
    this.rebuildShape(colorHex);
    if (typeof opacity === 'number') this.setOpacity(opacity);
    if (typeof visible === 'boolean') this.setVisibility(visible);
  }

  setEnabled(flags: Partial<{ cylinders: boolean; triangles: boolean; texts: boolean }>) {
    this.enabled = { ...this.enabled, ...flags };
    this.rebuildShape();
  }

  setTextSize(sz: number) {
    this.textSize = Math.max(0.1, sz || 1.0);
    this.rebuildShape();
  }

  private rebuildShape(uniformHexColor?: string) {
    const NGL = (window as any).NGL;
    if (!this.data) return;
    if (this.graphicsComponent) {
      try { this.graphicsComponent.stage.removeComponent(this.graphicsComponent); } catch {}
      this.graphicsComponent = null;
      this.graphicsRepr = null;
    }
  const shape = new NGL.Shape('Overlays');

    // Cylinders
    if (this.enabled.cylinders && Array.isArray(this.data.cylinders)) {
      for (const cyl of this.data.cylinders) {
        try {
          const s = this.vec3From(cyl.start || cyl.a || cyl.pos1 || cyl.p1);
          const e = this.vec3From(cyl.end || cyl.b || cyl.pos2 || cyl.p2);
          if (!s || !e) continue;
          const color = this.pickRgbColor(this.overrideColors.cylinders, uniformHexColor, cyl.color, [1, 0, 0]);
          const radius = typeof cyl.radius === 'number' ? cyl.radius : 0.1;
          shape.addCylinder(s, e, color, radius);
        } catch {}
      }
    }

    // Triangles (batch into one mesh: positions, colors per-vertex, indices)
    if (this.enabled.triangles && Array.isArray(this.data.triangles)) {
      const positions: number[] = [];
      const colors: number[] = [];
      const indices: number[] = [];
      let count = 0;
      for (const tri of this.data.triangles) {
        try {
          const vs = this.triangleVertices(tri);
          if (!vs) continue;
          const color = this.pickRgbColor(this.overrideColors.triangles, uniformHexColor, tri.color, [0, 1, 0]);
          positions.push(vs[0].x, vs[0].y, vs[0].z, vs[1].x, vs[1].y, vs[1].z, vs[2].x, vs[2].y, vs[2].z);
          // same color for 3 vertices
          colors.push(color[0], color[1], color[2], color[0], color[1], color[2], color[0], color[1], color[2]);
          indices.push(3 * count, 3 * count + 1, 3 * count + 2);
          count++;
        } catch {}
      }
      if (positions.length) {
        try { shape.addMesh(positions, colors, indices); } catch (e) { console.warn('addMesh failed', e); }
      }
    }

    // Text labels
    if (this.enabled.texts && Array.isArray(this.data.texts)) {
      for (const t of this.data.texts) {
        try {
          const p = this.vec3From(t.position || t.pos || t.coord || t.xyz || t.center);
          if (!p) continue;
          const label = (typeof t.text === 'string' ? t.text : (t.label || '')) as string;
          const color = this.pickRgbColor(this.overrideColors.texts, uniformHexColor, t.color, [0, 0, 0]);
          const sizePx = typeof t.size === 'number' ? t.size : this.textSize;
          const bufSize = sizePx / 2;
          // NGL.Shape.addText(position, color, size, text) – matches working prototype
          shape.addText([p.x, p.y, p.z], color, bufSize, label);
        } catch {}
      }
    }

  this.graphicsComponent = this.stage.addShape(shape);
    this.graphicsRepr = this.graphicsComponent.addRepresentation('buffer', { opacity: this.opacity });
    try { this.graphicsRepr.setParameters({ opacity: this.opacity }); } catch {}
  }

  // Choose RGB [0..1] color for NGL.Shape APIs
  private pickRgbColor(overrideHex?: string, uniformHex?: string, dataColor?: any, fallbackRgb?: [number, number, number]): [number, number, number] {
    if (typeof overrideHex === 'string') return this.hexToRgbArray(overrideHex);
    if (typeof uniformHex === 'string') return this.hexToRgbArray(uniformHex);
    if (typeof dataColor === 'string') return this.hexToRgbArray(dataColor);
    if (Array.isArray(dataColor) && dataColor.length === 3) return this.normalizeRgbArray(dataColor);
    return (fallbackRgb || [1, 0, 0]) as [number, number, number];
  }

  private hexToRgbArray(hex: string): [number, number, number] {
    const s = hex.startsWith('#') ? hex.slice(1) : hex;
    const expand = (ch: string) => ch + ch;
    let r = '00', g = '00', b = '00';
    if (s.length === 3) { r = expand(s[0]); g = expand(s[1]); b = expand(s[2]); }
    else if (s.length >= 6) { r = s.slice(0,2); g = s.slice(2,4); b = s.slice(4,6); }
    return [parseInt(r, 16)/255, parseInt(g, 16)/255, parseInt(b, 16)/255];
  }

  private normalizeRgbArray(rgb: number[]): [number, number, number] {
    const to01 = (v: number) => v > 1 ? Math.max(0, Math.min(1, v / 255)) : Math.max(0, Math.min(1, v));
    const r = to01(rgb[0] ?? 1), g = to01(rgb[1] ?? 0), b = to01(rgb[2] ?? 0);
    return [r, g, b];
  }

  private vec3From(arr?: any): any | null {
    const NGL = (window as any).NGL;
    if (!arr) return null;
    if (Array.isArray(arr) && arr.length >= 3) return new NGL.Vector3(arr[0], arr[1], arr[2]);
    return null;
  }

  private triangleVertices(tri: any): Array<any> | null {
    const NGL = (window as any).NGL;
    if (!tri) return null;
    if (tri.a && tri.b && tri.c) return [this.vec3From(tri.a), this.vec3From(tri.b), this.vec3From(tri.c)];
    if (tri.v1 && tri.v2 && tri.v3) return [this.vec3From(tri.v1), this.vec3From(tri.v2), this.vec3From(tri.v3)];
    if (Array.isArray(tri.vertices) && tri.vertices.length >= 3) return [this.vec3From(tri.vertices[0]), this.vec3From(tri.vertices[1]), this.vec3From(tri.vertices[2])];
    if (Array.isArray(tri.points) && tri.points.length >= 3) return [this.vec3From(tri.points[0]), this.vec3From(tri.points[1]), this.vec3From(tri.points[2])];
    return null;
  }
}
