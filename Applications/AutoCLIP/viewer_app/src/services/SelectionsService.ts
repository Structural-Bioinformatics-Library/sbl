import { safeFetch } from './utils';
import { StageFacade } from '../core/StageFacade';

// Input shape from 1.json: either a plain selection string or an object with extra props
export type SelectionDescriptor = {
  selection: string;
  rep?: string;        // e.g., 'spacefill', 'cartoon', 'licorice', 'surface', 'ball+stick'
  opacity?: number;    // 0..1
  color?: string;      // hex color; if omitted, a deterministic color will be assigned
  visible?: boolean;   // initial visibility (default true)
  compIndex?: number;  // which NGL component to apply this selection to (default 0)
  structure?: string;  // alternatively, target component by file/basename; resolved at render time
};
export type SelectionInputMap = Record<string, string | SelectionDescriptor>;
export type SelectionInputArray = Array<
  | string
  | (SelectionDescriptor & { name?: string })
  | { name: string; selection: string; rep?: string; opacity?: number; color?: string; visible?: boolean; compIndex?: number; structure?: string }
>;

export type SelectionInfo = {
  name: string;
  selection: string;
  rep: string;         // normalized, defaults to 'spacefill'
  opacity: number;     // normalized, defaults to 1.0
  color: string;       // always present
  visible: boolean;    // normalized, defaults to true
  compIndex: number;   // normalized, defaults to 0 (may be overridden by structure during render)
  structure?: string;  // optional structure identifier to resolve to compIndex lazily
};

export class SelectionsService {
  private selections: SelectionInfo[] = [];

  constructor(private stage: StageFacade) {}

  async load(viewPath = '1.json'): Promise<boolean> {
    try {
      const data = await safeFetch(viewPath);
      if (!data || !data.selections) return false;
      const raw = data.selections;
      if (Array.isArray(raw)) {
        this.selections = this.normalizeArray(raw as SelectionInputArray);
        return this.selections.length > 0;
      }
      if (typeof raw === 'object') {
        this.selections = this.normalize(raw as SelectionInputMap);
        return this.selections.length > 0;
      }
    } catch {}
    return false;
  }

  getAll(): SelectionInfo[] { return this.selections; }

  private normalize(raw: SelectionInputMap): SelectionInfo[] {
    const out: SelectionInfo[] = [];
    const names = Object.keys(raw || {});
    names.forEach((name, idx) => {
      const val = raw[name];
      const desc: SelectionDescriptor = typeof val === 'string' ? { selection: val } : (val || { selection: '' });
      const rep = desc.rep || 'spacefill';
      const opacity = typeof desc.opacity === 'number' ? Math.max(0, Math.min(1, desc.opacity)) : 1.0;
      const visible = desc.visible !== false;
      const compIndex = typeof desc.compIndex === 'number' ? desc.compIndex : 0;
      const color = desc.color || this.defaultColor(name, idx);
      const structure = desc.structure;
      out.push({ name, selection: desc.selection || '', rep, opacity, color, visible, compIndex, structure });
    });
    return out;
  }

  private normalizeArray(arr: SelectionInputArray): SelectionInfo[] {
    const out: SelectionInfo[] = [];
    arr.forEach((item, idx) => {
      if (typeof item === 'string') {
        const name = `Selection ${idx + 1}`;
        const selection = item;
        const rep = 'spacefill';
        const opacity = 1.0;
        const visible = true;
        const compIndex = 0;
        const color = this.defaultColor(name, idx);
        out.push({ name, selection, rep, opacity, color, visible, compIndex });
        return;
      }
      const anyItem: any = item || {};
      const name: string = anyItem.name || anyItem.label || anyItem.id || `Selection ${idx + 1}`;
      const selection: string = anyItem.selection || '';
      const rep: string = anyItem.rep || 'spacefill';
      const opacity: number = (typeof anyItem.opacity === 'number') ? Math.max(0, Math.min(1, anyItem.opacity)) : 1.0;
      const visible: boolean = anyItem.visible !== false;
      const compIndex: number = (typeof anyItem.compIndex === 'number') ? anyItem.compIndex : 0;
      const color: string = anyItem.color || this.defaultColor(name, idx);
      const structure: string | undefined = typeof anyItem.structure === 'string' ? anyItem.structure : undefined;
      out.push({ name, selection, rep, opacity, color, visible, compIndex, structure });
    });
    return out;
  }

  // Default color palette aligned with old viewer
  private palette = [
    '#e41a1c','#377eb8','#4daf4a','#984ea3','#ff7f00',
    '#ffff33','#a65628','#f781bf','#999999','#66c2a5',
    '#fc8d62','#8da0cb','#e78ac3','#a6d854','#ffd92f',
    '#e5c494','#b3de69','#fccde5','#d9d9d9','#bc80bd'
  ];

  defaultColor(name: string, index = 0): string {
    // Use a stable hash of the name to pick a color deterministically.
    const h = this.hashName(name);
    const idx = Math.abs(h) % this.palette.length;
    return this.palette[idx];
  }

  private hashName(name: string): number {
    let h = 0;
    for (let i = 0; i < name.length; i++) {
      h = ((h << 5) - h) + name.charCodeAt(i);
      h |= 0; // convert to 32-bit int
    }
    return h;
  }
}
