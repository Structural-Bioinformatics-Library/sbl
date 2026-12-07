import { StageFacade } from '../core/StageFacade';

export class OptionsControls {
  constructor(private stage: StageFacade) {}

  init() {
    const container = this.ensureTopControlsContainer();
    const panel = document.createElement('div');
    panel.id = 'options-controls';
    panel.style.cssText = 'position:relative; width:220px; background:rgba(255,255,255,0.95); border:1px solid #ddd; border-radius:6px; box-shadow:0 2px 6px rgba(0,0,0,0.15); font-family:Arial,sans-serif; font-size:12px;';
    panel.innerHTML = `
      <div style="padding:10px;">
        <div style="display:flex; align-items:center; justify-content:space-between; margin-bottom:6px;">
          <strong>Options</strong>
        </div>
        <div style="display:grid; grid-template-columns: 1fr; gap:6px;">
          <button id="opt-reset" style="padding:6px;">Reset View</button>
          <button id="opt-save" style="padding:6px;">Save PNG</button>
          <label style="display:flex; align-items:center; gap:8px;">
            <input type="checkbox" id="opt-show-base" checked />
            <span>Show base structure</span>
          </label>
        </div>
      </div>
    `;
    container.appendChild(panel);
    this.registerTab(panel, 'Options');

    const btnReset = panel.querySelector('#opt-reset') as HTMLButtonElement;
    const btnSave = panel.querySelector('#opt-save') as HTMLButtonElement;
    const chkShowBase = panel.querySelector('#opt-show-base') as HTMLInputElement;
    btnReset.addEventListener('click', () => this.stage.autoView());
    btnSave.addEventListener('click', () => this.stage.saveImage());
    chkShowBase.addEventListener('change', () => this.stage.setBaseStructureVisibility(chkShowBase.checked));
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
}
