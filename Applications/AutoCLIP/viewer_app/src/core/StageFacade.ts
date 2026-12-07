export class StageFacade {
  private stage: any;
  private components: any[] = [];
  // Track metadata for each loaded component (e.g., source file path)
  private componentFiles: string[] = [];
  // Optional friendly names provided in 1.json structures entries
  private componentNames: (string | undefined)[] = [];

  constructor(private viewportId = 'viewport') {}

  init(): boolean {
    const NGL = (window as any).NGL;
    if (!NGL) { console.error('NGL not found'); return false; }
  this.stage = new NGL.Stage(this.viewportId, { backgroundColor: 'white', quality: 'medium', sampleLevel: 1 });
    this.stage.setParameters({ ambientColor: 0xffffff, ambientIntensity: 0.4, lightColor: 0xffffff, lightIntensity: 1.0 });
    window.addEventListener('resize', () => this.stage.handleResize(), false);
    return true;
  }

  async loadFile(file: string): Promise<number> {
    const comp = await this.stage.loadFile(file);
    this.components.push(comp);
    this.componentFiles.push(file || '');
    this.componentNames.push(undefined);
    return this.components.length - 1;
  }

  getComponent(index: number) { return this.components[index]; }

  setComponentName(index: number, name: string | undefined) {
    if (typeof index === 'number' && index >= 0 && index < this.componentNames.length) {
      this.componentNames[index] = name;
    }
  }

  // Resolve a component index from a provided identifier:
  // - number: return directly (clamped to range)
  // - string: try exact match on file path, then basename match (case-insensitive)
  resolveComponentIndex(identifier: number | string | undefined | null): number {
    if (typeof identifier === 'number' && !Number.isNaN(identifier)) {
      const idx = Math.max(0, Math.min(this.components.length - 1, identifier));
      return idx;
    }
    if (typeof identifier === 'string' && identifier.length > 0) {
      const files = this.componentFiles;
      const names = this.componentNames;
      // Name match (case-insensitive)
      const nameIdx = names.findIndex(n => (n || '').toLowerCase() === identifier.toLowerCase());
      if (nameIdx >= 0) return nameIdx;
      // Exact match first
      const exact = files.findIndex(f => f === identifier);
      if (exact >= 0) return exact;
      // Basename match (case-insensitive)
      const targetBase = identifier.split(/[\\\/]/).pop() || identifier;
      const idx = files.findIndex(f => {
        const base = (f || '').split(/[\\\/]/).pop() || f;
        return base.toLowerCase() === targetBase.toLowerCase();
      });
      if (idx >= 0) return idx;
    }
    // Fallback to first component
    return 0;
  }

  addShape(shape: any) {
    const comp = this.stage.addComponentFromObject(shape);
    return comp;
  }

  autoView() { try { this.stage.autoView(); } catch {} }

  async saveImage(filename = 'ngl-structure.png') {
    try {
      const blob = await this.stage.makeImage({ factor: 2, antialias: true, trim: false, transparent: false });
      const url = window.URL.createObjectURL(blob);
      const link = document.createElement('a');
      link.href = url;
      link.download = filename;
      link.click();
      window.URL.revokeObjectURL(url);
    } catch (e) { console.warn('Failed to save image', e); }
  }

  // Toggle visibility of the initial/base structure representation across all components
  setBaseStructureVisibility(visible: boolean) {
    try {
      this.components.forEach((comp: any) => {
        const reps = (comp as any).reprList || [];
        reps.forEach((r: any) => {
          try {
            if (r && r.parameters && (r.parameters.name === 'base-structure')) {
              r.setVisibility(visible);
            }
          } catch {}
        });
      });
    } catch {}
  }
}
