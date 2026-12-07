import { StageFacade } from '../core/StageFacade';
import { StructureService } from '../services/StructureService';
import { PostAnalysisLoader } from '../services/PostAnalysisLoader';
import { RepresentationService } from '../services/RepresentationService';
import { GraphicsService } from '../services/GraphicsService';
import { StructureControls } from './StructureControls';
import { GraphicsControls } from './GraphicsControls';
import { SelectionsService } from '../services/SelectionsService';
import { SelectionsControls } from './SelectionsControls';
import { OptionsControls } from './OptionsControls';

export class Presenter {
  constructor(
    private stage: StageFacade,
    private structures: StructureService,
    private loader: PostAnalysisLoader,
    private reps: RepresentationService,
    private graphics: GraphicsService,
  ) {}

  async init(viewJsonPath = '1.json') {
    if (!this.stage.init()) return;

    // Create tabs immediately (Selections empty, Graphics, Options)
    try { const selSvc = new SelectionsService(this.stage); const sctrl = new SelectionsControls(this.stage, selSvc); sctrl.init(); } catch {}
    try { const gc = new GraphicsControls(this.graphics); gc.init(); } catch {}
    try { const oc = new OptionsControls(this.stage); oc.init(); } catch {}

    // Load structures and view
    const structureItems = await this.structures.loadStructuresJson(viewJsonPath);
    if (structureItems.length) await this.structures.loadAll(structureItems);
    const view = await this.loader.loadFirstView(viewJsonPath);
    if (view) {
      this.reps.apply(view.structures, view.representations || []);
      // If preferences indicate chains should be visible by default, hide the base structure
      try {
        const prefs: any = (view as any).preferences || {};
        if (prefs && prefs.chainsVisibleByDefault === true) {
          this.stage.setBaseStructureVisibility(false);
          const chk = document.getElementById('opt-show-base') as HTMLInputElement | null;
          if (chk) chk.checked = false;
        }
      } catch {}
    }
    try { await this.graphics.loadOverlaysFromView(viewJsonPath); } catch {}

    // Initialize Structure Controls after structures are loaded and base reps applied
    try {
      const labels = structureItems.map((it: any) => typeof it === 'string' ? it : (it.name || it.file || 'Structure'));
      const sc = new StructureControls(this.stage);
      sc.init(labels);
    } catch {}

    // Load selections after and refresh the existing panel
    try {
      const svc = new SelectionsService(this.stage);
      const ok = await svc.load(viewJsonPath);
      if (ok) {
        const existing = document.getElementById('selections-controls');
        if (existing) {
          const ctrl = new SelectionsControls(this.stage, svc);
          ctrl.refresh();
        }
      }
    } catch {}

    const status = document.getElementById('status');
    if (status) status.textContent = `Loaded ${structureItems.length} structure(s)`;
  }
}
