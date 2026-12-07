import { StageFacade } from '../core/StageFacade';

type RepRecord = {
  id: number;
  compIndex: number;
  type: string;
  selection: string;
  colorScheme?: string;
  color?: string;
  opacity: number;
  visible: boolean;
  repr: any;
};

export class StructureControls {
  private reps: RepRecord[] = [];
  private counter = 1;

  constructor(private stage: StageFacade) {}

  init(structureFiles: string[]) {
    const container = this.ensureTopControlsContainer();
    const panel = document.createElement('div');
    panel.style.cssText = `position: relative; width: 380px; max-height: 60vh; overflow: auto; background: rgba(255,255,255,0.95); border: 1px solid #ddd; border-radius: 6px; box-shadow: 0 2px 6px rgba(0,0,0,0.15); font-family: Arial, sans-serif; font-size: 12px;`;
    panel.id = 'structure-controls';

    panel.innerHTML = `
      <div style="padding:10px;">
        <div style="display:flex; align-items:center; justify-content:space-between; margin-bottom:6px;">
          <strong>Structure Controls</strong>
          <button id="sc-collapse" style="padding:2px 6px; font-size:11px;">−</button>
        </div>
        <div id="sc-body">
          <div style="border:1px solid #eee; padding:8px; border-radius:4px; margin-bottom:10px; background:#fafafa;">
            <div style="display:grid; grid-template-columns: 1fr 1fr; gap:6px; margin-bottom:6px;">
              <label>Structure</label>
              <select id="sc-structure"></select>
              <label>Type</label>
              <select id="sc-type">
                <option value="cartoon">Cartoon</option>
                <option value="backbone">Backbone</option>
                <option value="licorice">Licorice</option>
                <option value="ball+stick">Ball & Stick</option>
                <option value="spacefill">Space Fill</option>
                <option value="surface">Surface</option>
                <option value="tube">Tube</option>
                <option value="trace">Trace</option>
              </select>
              <label>Color Scheme</label>
              <select id="sc-colorScheme">
                <option value="chainname" selected>Chain</option>
                <option value="residueindex">Residue Index</option>
                <option value="element">Element</option>
                <option value="resname">Residue Name</option>
                <option value="sstruc">Secondary Structure</option>
                <option value="hydrophobicity">Hydrophobicity</option>
                <option value="bfactor">B-factor</option>
                <option value="uniform">Uniform</option>
              </select>
              <label>Color</label>
              <input id="sc-color" type="color" value="#ff0000" />
              <label>Opacity</label>
              <input id="sc-opacity" type="range" min="0" max="1" step="0.05" value="1" />
              <label>Visible</label>
              <input id="sc-visible" type="checkbox" checked />
            </div>
            <div style="margin-bottom:6px;">
              <label>Selection</label>
              <textarea id="sc-selection" rows="2" style="width:100%; box-sizing:border-box;">protein</textarea>
            </div>
            <button id="sc-add" style="width:100%; padding:6px;">Add Representation</button>
          </div>

          <div>
            <strong>Representations</strong>
            <div id="sc-reps" style="margin-top:6px;"></div>
          </div>
        </div>
      </div>
    `;

  container.appendChild(panel);
  this.registerTab(panel, 'Structure', true);

    const collapseBtn = panel.querySelector('#sc-collapse') as HTMLButtonElement;
    const body = panel.querySelector('#sc-body') as HTMLDivElement;
    collapseBtn.addEventListener('click', () => {
      const hidden = body.style.display === 'none';
      body.style.display = hidden ? 'block' : 'none';
      collapseBtn.textContent = hidden ? '−' : '+';
    });

    // Populate structures list
    const selStruct = panel.querySelector('#sc-structure') as HTMLSelectElement;
    const comps: number[] = [];
    for (let i = 0; ; i++) {
      const c = this.stage.getComponent(i);
      if (!c) break;
      comps.push(i);
    }
    comps.forEach((idx) => {
      const opt = document.createElement('option');
      const label = structureFiles[idx] || `Structure ${idx + 1}`;
      opt.value = String(idx);
      opt.textContent = label;
      selStruct.appendChild(opt);
    });

  const addBtn = panel.querySelector('#sc-add') as HTMLButtonElement;
    addBtn.addEventListener('click', () => this.handleAdd(panel));

    // Initial toggle of color input depending on colorScheme
    const cs = panel.querySelector('#sc-colorScheme') as HTMLSelectElement;
    const colorInput = panel.querySelector('#sc-color') as HTMLInputElement;
    const toggleColor = () => { colorInput.disabled = cs.value !== 'uniform'; };
    cs.addEventListener('change', toggleColor);
    toggleColor();
    // Seed with existing representations so they can be controlled
    try {
      comps.forEach((compIndex) => {
        const comp = (this as any).stage.getComponent(compIndex);
        const list = (comp?.reprList || []).slice();
        list.forEach((r: any) => {
          try {
            const p = r.getParameters ? r.getParameters() : {};
            const rec: RepRecord = {
              id: this.counter++,
              compIndex,
              type: (r.name || p.type || 'rep'),
              selection: p.sele || 'protein',
              colorScheme: p.colorScheme,
              color: p.color,
              opacity: typeof p.opacity === 'number' ? p.opacity : 1.0,
              visible: typeof r.getVisibility === 'function' ? !!r.getVisibility() : true,
              repr: r
            };
            this.reps.push(rec);
          } catch {}
        });
      });
      this.renderReps(panel);
    } catch {}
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

  private registerTab(panel: HTMLElement, title: string, makeDefault = false) {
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
    // Hide by default; activate if first/default
    panel.style.display = 'none';
    const anyActive = Array.from(tabs.children).some((b: any) => b.classList?.contains('active'));
    if (makeDefault && !anyActive) {
      this.activatePanel(panel.id);
    }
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

  private handleAdd(panel: HTMLElement) {
    const compIndex = parseInt((panel.querySelector('#sc-structure') as HTMLSelectElement).value || '0', 10) || 0;
    const type = (panel.querySelector('#sc-type') as HTMLSelectElement).value || 'cartoon';
    const selection = ((panel.querySelector('#sc-selection') as HTMLTextAreaElement).value || 'protein').trim();
    const colorScheme = (panel.querySelector('#sc-colorScheme') as HTMLSelectElement).value || 'chainname';
    const color = (panel.querySelector('#sc-color') as HTMLInputElement).value || '#ff0000';
    const opacity = parseFloat((panel.querySelector('#sc-opacity') as HTMLInputElement).value) || 1.0;
    const visible = (panel.querySelector('#sc-visible') as HTMLInputElement).checked;

    const comp = this.stage.getComponent(compIndex);
    if (!comp) return;

    const params: any = { sele: selection, opacity, roughness: 0.4, metalness: 0.0 };
    if (colorScheme === 'uniform') params.color = color; else params.colorScheme = colorScheme;

    const repr = comp.addRepresentation(type, params);
    repr.setVisibility(visible);

    const rec: RepRecord = { id: this.counter++, compIndex, type, selection, colorScheme, color, opacity, visible, repr };
    this.reps.push(rec);
    this.renderReps(panel);
  }

  private renderReps(panel: HTMLElement) {
    const container = panel.querySelector('#sc-reps') as HTMLDivElement;
    container.innerHTML = '';
    if (!this.reps.length) {
      container.innerHTML = '<div style="color:#666;">No representations added.</div>';
      return;
    }
    this.reps.forEach((r) => {
      const row = document.createElement('div');
      row.style.cssText = 'border:1px solid #eee; border-radius:4px; padding:6px; margin-bottom:6px; background:#fff;';
      row.innerHTML = `
        <div style="display:grid; grid-template-columns: 1fr 1fr; gap:6px; align-items:center;">
          <div style="grid-column: span 2; font-weight:bold;">${r.type} (P${r.compIndex + 1})</div>
          <label>Selection</label>
          <input data-k="selection" type="text" value="${r.selection}" />
          <label>Color Scheme</label>
          <select data-k="colorScheme">
            <option value="chainname" ${r.colorScheme === 'chainname' ? 'selected' : ''}>Chain</option>
            <option value="residueindex" ${r.colorScheme === 'residueindex' ? 'selected' : ''}>Residue Index</option>
            <option value="element" ${r.colorScheme === 'element' ? 'selected' : ''}>Element</option>
            <option value="resname" ${r.colorScheme === 'resname' ? 'selected' : ''}>Residue Name</option>
            <option value="sstruc" ${r.colorScheme === 'sstruc' ? 'selected' : ''}>Secondary Structure</option>
            <option value="hydrophobicity" ${r.colorScheme === 'hydrophobicity' ? 'selected' : ''}>Hydrophobicity</option>
            <option value="bfactor" ${r.colorScheme === 'bfactor' ? 'selected' : ''}>B-factor</option>
            <option value="uniform" ${r.colorScheme === 'uniform' ? 'selected' : ''}>Uniform</option>
          </select>
          <label>Color</label>
          <input data-k="color" type="color" value="${r.color || '#ff0000'}" ${r.colorScheme === 'uniform' ? '' : 'disabled'} />
          <label>Opacity</label>
          <input data-k="opacity" type="range" min="0" max="1" step="0.05" value="${r.opacity}" />
          <label>Visible</label>
          <input data-k="visible" type="checkbox" ${r.visible ? 'checked' : ''} />
          <div style="grid-column: span 2; display:flex; gap:6px; justify-content:flex-end;">
            <button data-act="apply" style="padding:4px 8px;">Apply</button>
            <button data-act="delete" style="padding:4px 8px; background:#dc3545; color:#fff;">Delete</button>
          </div>
        </div>
      `;

      // Wire events
      const inputSelection = row.querySelector('input[data-k="selection"]') as HTMLInputElement;
      const selColorScheme = row.querySelector('select[data-k="colorScheme"]') as HTMLSelectElement;
      const inputColor = row.querySelector('input[data-k="color"]') as HTMLInputElement;
      const inputOpacity = row.querySelector('input[data-k="opacity"]') as HTMLInputElement;
      const cbVisible = row.querySelector('input[data-k="visible"]') as HTMLInputElement;
      const btnApply = row.querySelector('button[data-act="apply"]') as HTMLButtonElement;
      const btnDelete = row.querySelector('button[data-act="delete"]') as HTMLButtonElement;

      selColorScheme.addEventListener('change', () => {
        inputColor.disabled = selColorScheme.value !== 'uniform';
      });

      btnApply.addEventListener('click', () => {
        r.selection = inputSelection.value.trim();
        r.colorScheme = selColorScheme.value;
        r.color = inputColor.value;
        r.opacity = Math.max(0, Math.min(1, parseFloat(inputOpacity.value) || 1));
        r.visible = cbVisible.checked;
        this.applyRecord(r);
      });

      btnDelete.addEventListener('click', () => {
        const comp = this.stage.getComponent(r.compIndex);
        try { comp.removeRepresentation(r.repr); } catch {}
        this.reps = this.reps.filter(x => x.id !== r.id);
        this.renderReps(panel);
      });

      container.appendChild(row);
    });
  }

  private applyRecord(r: RepRecord) {
    try {
      // First, update selection explicitly; setSelection is the reliable API in NGL
      try {
        if (typeof (r.repr as any).setSelection === 'function') {
          (r.repr as any).setSelection(r.selection || 'protein');
        } else {
          r.repr.setParameters({ sele: r.selection || 'protein' });
        }
      } catch {}

      // Then, update visual parameters
      const params: any = { opacity: r.opacity };
      if (r.colorScheme === 'uniform') {
        params.colorScheme = 'uniform';
        params.color = r.color;
      } else {
        params.colorScheme = r.colorScheme;
      }
      try { r.repr.setParameters(params); } catch {}
      // If color wasn’t applied via parameters, try explicit setColor API
      if (r.colorScheme === 'uniform' && r.color && typeof (r.repr as any).setColor === 'function') {
        try { (r.repr as any).setColor(r.color); } catch {}
      }
      r.repr.setVisibility(r.visible);
    } catch (e) {
      console.warn('Failed to apply representation params', e);
    }
  }
}
