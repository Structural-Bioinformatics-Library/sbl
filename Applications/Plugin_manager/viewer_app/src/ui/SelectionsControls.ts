import { StageFacade } from '../core/StageFacade';
import { SelectionsService, SelectionInfo } from '../services/SelectionsService';
import { SelectionNormalizer, TLCSelectionNormalizer } from '../core/SelectionNormalizer';

type NamedRep = { name: string; selection: string; compIndex: number; type: string; color: string; opacity: number; rep: any };

export class SelectionsControls {
  private reps: Record<string, NamedRep> = {};
  private normalizer: SelectionNormalizer = new TLCSelectionNormalizer();

  constructor(private stage: StageFacade, private service: SelectionsService) {}

  init() {
  const selections = this.service.getAll();

  const container = this.ensureTopControlsContainer();
  const panel = document.createElement('div');
  panel.id = 'selections-controls';
  panel.style.cssText = 'position:relative; width:320px; background:rgba(255,255,255,0.95); border:1px solid #ddd; border-radius:6px; box-shadow:0 2px 6px rgba(0,0,0,0.15); font-family:Arial,sans-serif; font-size:12px;';
    panel.innerHTML = `
      <div style="padding:10px;">
        <div style="display:flex; align-items:center; justify-content:space-between; margin-bottom:6px;">
          <strong>Selections</strong>
          <div>
            <button id="sel-collapse" style="padding:2px 6px; font-size:11px;">−</button>
          </div>
        </div>
        <div id="sel-body"></div>
      </div>
    `;
  container.appendChild(panel);
  this.registerTab(panel, 'Selections');

    const body = panel.querySelector('#sel-body') as HTMLDivElement;
    const collapseBtn = panel.querySelector('#sel-collapse') as HTMLButtonElement;
    collapseBtn.addEventListener('click', () => {
      const hidden = body.style.display === 'none';
      body.style.display = hidden ? 'block' : 'none';
      collapseBtn.textContent = hidden ? '−' : '+';
    });

  // Removed Show All / Hide All controls for now

    this.buildRows(body, selections);
  }

  refresh() {
    const panel = document.getElementById('selections-controls');
    if (!panel) return;
    const body = panel.querySelector('#sel-body') as HTMLDivElement;
    if (!body) return;
    body.innerHTML = '';
    this.reps = {};
    const selections = this.service.getAll();
    this.buildRows(body, selections);
  }

  private ensureTopControlsContainer(): HTMLDivElement {
    let root = document.getElementById('top-controls') as HTMLDivElement | null;
    if (!root) {
      root = document.createElement('div');
      root.id = 'top-controls';
      root.style.cssText = [
        'position:absolute', 'left:10px', 'right:10px', 'top:10px', 'z-index:10',
        'background:transparent'
      ].join(';');
      const tabs = document.createElement('div');
      tabs.id = 'top-controls-tabs';
      tabs.style.cssText = 'display:flex; gap:8px; flex-wrap:wrap; align-items:flex-end; margin-bottom:6px;';
      const content = document.createElement('div');
      content.id = 'top-controls-content';
      content.style.cssText = 'display:block;';
      root.appendChild(tabs);
      root.appendChild(content);
      document.body.appendChild(root);
    }
    const content = document.getElementById('top-controls-content') as HTMLDivElement;
    return content;
  }

  private registerTab(panel: HTMLElement, title: string) {
    const tabs = document.getElementById('top-controls-tabs') as HTMLDivElement;
    if (!tabs) return;
    const tabId = `tab-${panel.id}`;
    if (!document.getElementById(tabId)) {
      const btn = document.createElement('button');
      btn.id = tabId;
      btn.textContent = title;
      btn.style.cssText = 'padding:4px 10px; border:1px solid #ccc; background:#fff; border-radius:4px; cursor:pointer;';
      btn.addEventListener('click', () => this.activatePanel(panel.id));
      tabs.appendChild(btn);
    }
    panel.style.display = 'none';
  }

  private activatePanel(panelId: string) {
    const content = document.getElementById('top-controls-content');
    if (!content) return;
    Array.from(content.children).forEach((el: any) => { (el as HTMLElement).style.display = 'none'; });
    const target = document.getElementById(panelId);
    if (target) (target as HTMLElement).style.display = 'block';
    const tabs = document.getElementById('top-controls-tabs');
    if (!tabs) return;
    Array.from(tabs.children).forEach((b: any) => { b.classList?.remove('active'); (b as HTMLElement).style.background = '#fff'; });
    const btn = document.getElementById(`tab-${panelId}`) as HTMLButtonElement | null;
    if (btn) { btn.classList.add('active'); btn.style.background = '#e9ecef'; }
  }

  private buildRows(body: HTMLDivElement, selections: SelectionInfo[]) {
    if (!selections || selections.length === 0) {
      const empty = document.createElement('div');
      empty.style.cssText = 'color:#666; font-size:11px;';
      empty.textContent = 'No named selections loaded.';
      body.appendChild(empty);
      return;
    }
    selections.forEach((info) => {
      const name = info.name;
  const sele = info.selection || '';
  const normSel = this.normalizer.normalize(sele) || sele;
      const color = info.color || this.service.defaultColor(name);
      const type = info.rep || 'spacefill';
      const opacity = typeof info.opacity === 'number' ? info.opacity : 1.0;
      // Resolve target component: prefer structure identifier if provided, else use compIndex
      const compIndex = (info.structure && info.structure.length)
        ? this.stage.resolveComponentIndex(info.structure)
        : (typeof info.compIndex === 'number' ? info.compIndex : 0);
      const comp = this.stage.getComponent(compIndex);
      let rep: any = null;
      try {
        if (comp) {
          rep = comp.addRepresentation(type, { sele: normSel, name: `named-${name}`, color, opacity });
          rep.setVisibility(info.visible !== false);
        }
      } catch {}
  this.reps[name] = { name, selection: normSel, compIndex, type, color, opacity, rep };

      const row = document.createElement('div');
      row.style.cssText = 'border:1px solid #eee; border-radius:4px; padding:6px; margin-bottom:6px; background:#fff; display:grid; grid-template-columns: 22px 1fr 90px 64px 100px; gap:6px; align-items:center;';
      row.innerHTML = `
        <input type="checkbox" data-k="vis" ${rep ? (info.visible !== false ? 'checked' : '') : ''} title="Toggle ${name}" />
        <div style="font-weight:bold; color:${color};">${name}</div>
        <select data-k="type" title="Representation">
          <option value="spacefill" ${type==='spacefill' ? 'selected' : ''}>Sphere</option>
          <option value="cartoon" ${type==='cartoon' ? 'selected' : ''}>Cartoon</option>
          <option value="licorice" ${type==='licorice' ? 'selected' : ''}>Licorice</option>
          <option value="ball+stick" ${type==='ball+stick' ? 'selected' : ''}>Ball&Stick</option>
          <option value="surface" ${type==='surface' ? 'selected' : ''}>Surface</option>
        </select>
        <input type="color" data-k="color" class="chain-palette" value="${color}" title="Color for ${name}" />
        <label style="display:flex; align-items:center; gap:6px; font-size:11px;">
          <span style="color:#555;">Opacity</span>
          <input type="range" data-k="opacity" min="0" max="1" step="0.05" value="${opacity}" title="Opacity for ${name}" />
        </label>
      `;

      const cb = row.querySelector('input[data-k="vis"]') as HTMLInputElement;
      const selType = row.querySelector('select[data-k="type"]') as HTMLSelectElement;
      const colorInput = row.querySelector('input[data-k="color"]') as HTMLInputElement;
      const opacityInput = row.querySelector('input[data-k="opacity"]') as HTMLInputElement;
      cb.addEventListener('change', () => {
        try { rep?.setVisibility(cb.checked); } catch {}
      });
      selType.addEventListener('change', () => {
        const newType = selType.value;
        try {
          const comp2 = this.stage.getComponent(compIndex);
          if (comp2 && rep) comp2.removeRepresentation(rep);
          if (comp2) {
            const newOpacity = parseFloat(opacityInput?.value || `${opacity}`) || opacity;
            rep = comp2.addRepresentation(newType, { sele: normSel, name: `named-${name}`, color, opacity: newOpacity });
            rep.setVisibility(cb.checked);
          }
          this.reps[name].type = newType;
          this.reps[name].rep = rep;
        } catch (e) { console.warn('Rep change error', name, e); }
      });
      colorInput.addEventListener('input', () => {
        const newColor = colorInput.value;
        try {
          rep?.setParameters({ color: newColor });
          (row.children[1] as HTMLElement).style.color = newColor;
          this.reps[name].color = newColor;
        } catch (e) { console.warn('Color update error', name, e); }
      });
      if (opacityInput) {
        opacityInput.addEventListener('input', () => {
          const newOpacity = parseFloat(opacityInput.value);
          if (isNaN(newOpacity)) return;
          try {
            rep?.setParameters({ opacity: newOpacity });
            this.reps[name].opacity = newOpacity;
          } catch (e) { console.warn('Opacity update error', name, e); }
        });
      }

      body.appendChild(row);
    });
  }
}
