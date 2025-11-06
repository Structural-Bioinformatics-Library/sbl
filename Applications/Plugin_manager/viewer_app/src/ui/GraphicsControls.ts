import { GraphicsService } from '../services/GraphicsService';

export class GraphicsControls {
  constructor(private graphics: GraphicsService) {}

  init() {
    const container = this.ensureTopControlsContainer();
    const panel = document.createElement('div');
    panel.id = 'graphics-controls';
    panel.style.cssText = 'position:relative; width:300px; background:rgba(255,255,255,0.95); border:1px solid #ddd; border-radius:6px; box-shadow:0 2px 6px rgba(0,0,0,0.15); font-family:Arial,sans-serif; font-size:12px;';
    panel.innerHTML = `
      <div style="padding:10px;">
        <div style="display:flex; align-items:center; justify-content:space-between; margin-bottom:6px;">
          <strong>Graphics Overlays</strong>
          <button id="gc-collapse" style="padding:2px 6px; font-size:11px;">−</button>
        </div>
        <div id="gc-body">
          <div style="display:grid; grid-template-columns: 1fr 1fr; gap:6px; align-items:center;">
            <label style="grid-column: span 2; margin-top:2px;">Enable Overlays</label>
            <label>Cylinders</label>
            <input id="gc-enable-cylinders" type="checkbox" checked />
            <label>Triangles</label>
            <input id="gc-enable-triangles" type="checkbox" checked />
            <label>Text Labels</label>
            <input id="gc-enable-texts" type="checkbox" checked />
            <div style="grid-column: span 2; height:1px; background:#eee; margin:4px 0;"></div>
            <label>Cylinders Color</label>
            <input id="gc-color-cyl" type="color" value="#ff0000" />
            <label>Triangles Color</label>
            <input id="gc-color-tri" type="color" value="#0000ff" />
            <label>Uniform Color</label>
            <input id="gc-color" type="color" value="#000000" />
            <label>Opacity</label>
            <input id="gc-opacity" type="range" min="0" max="1" step="0.05" value="1" />
            <label>Visible</label>
            <input id="gc-visible" type="checkbox" checked />
            <label>Text Size</label>
            <input id="gc-text-size" type="range" min="8" max="32" step="1" value="18" />
          </div>
          <div style="margin-top:8px; display:flex; gap:6px; justify-content:flex-end;">
            <button id="gc-apply" style="padding:4px 8px;">Apply</button>
            <button id="gc-hide" style="padding:4px 8px;">Hide</button>
            <button id="gc-show" style="padding:4px 8px;">Show</button>
          </div>
        </div>
      </div>
    `;
  container.appendChild(panel);
  this.registerTab(panel, 'Graphics');

    const collapseBtn = panel.querySelector('#gc-collapse') as HTMLButtonElement;
    const body = panel.querySelector('#gc-body') as HTMLDivElement;
    collapseBtn.addEventListener('click', () => {
      const hidden = body.style.display === 'none';
      body.style.display = hidden ? 'block' : 'none';
      collapseBtn.textContent = hidden ? '−' : '+';
    });

    const color = panel.querySelector('#gc-color') as HTMLInputElement;
    const colorCyl = panel.querySelector('#gc-color-cyl') as HTMLInputElement;
    const colorTri = panel.querySelector('#gc-color-tri') as HTMLInputElement;
    const opacity = panel.querySelector('#gc-opacity') as HTMLInputElement;
    const visible = panel.querySelector('#gc-visible') as HTMLInputElement;
    const textSize = panel.querySelector('#gc-text-size') as HTMLInputElement;
    const enCyl = panel.querySelector('#gc-enable-cylinders') as HTMLInputElement;
    const enTri = panel.querySelector('#gc-enable-triangles') as HTMLInputElement;
    const enTxt = panel.querySelector('#gc-enable-texts') as HTMLInputElement;
    const apply = panel.querySelector('#gc-apply') as HTMLButtonElement;
    const hide = panel.querySelector('#gc-hide') as HTMLButtonElement;
    const show = panel.querySelector('#gc-show') as HTMLButtonElement;

    apply.addEventListener('click', () => {
      this.graphics.applyStyle({
        colorHex: color.value,
        colorCylHex: colorCyl.value,
        colorTriHex: colorTri.value,
        opacity: parseFloat(opacity.value),
        visible: visible.checked,
        textSize: parseFloat(textSize.value),
        enabled: { cylinders: enCyl.checked, triangles: enTri.checked, texts: enTxt.checked },
      });
    });
    hide.addEventListener('click', () => this.graphics.setVisibility(false));
    show.addEventListener('click', () => this.graphics.setVisibility(true));
  }

  private ensureTopControlsContainer(): HTMLDivElement {
    // Ensure a unified top controls container with tabs and content area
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
    // Hide panel initially; activation chooses which one to show
    panel.style.display = 'none';
    // If no active tab yet, don't auto-activate here; StructureControls will set default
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
}
