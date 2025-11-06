import type { Structure, StructureDescriptor } from '../core/types';
import { safeFetch } from './utils';
import { StageFacade } from '../core/StageFacade';

export class StructureService {
  constructor(private stage: StageFacade) {}

  async loadStructuresJson(viewPath = '1.json'): Promise<Array<string | StructureDescriptor>> {
    // Only load embedded structures from specified view JSON; if absent/empty, return []
    try {
      const embedded = await safeFetch(viewPath);
      if (embedded && Array.isArray(embedded.structures)) {
        return embedded.structures as Array<string | StructureDescriptor>;
      }
    } catch {}
    return [];
  }

  async loadAll(items: Array<string | StructureDescriptor>): Promise<void> {
    for (const it of items) {
      const desc: StructureDescriptor = typeof it === 'string' ? { file: it } : it;
      const idx = await this.stage.loadFile(desc.file);
      // Register a friendly name for this component (if provided)
      if (desc.name) {
        try { this.stage.setComponentName(idx, desc.name); } catch {}
      }
      try {
        const comp = this.stage.getComponent(idx);
        // Only add an initial representation if descriptor specifies it
        if (desc.rep) {
          const type = desc.rep;
          const params: any = {
            name: desc.name || 'base-structure',
            sele: desc.selection || 'protein',
          };
          if (desc.colorScheme) params.colorScheme = desc.colorScheme;
          if (desc.color) {
            // Use uniform color when explicit color provided
            params.color = desc.color;
          }
          if (typeof desc.opacity === 'number') params.opacity = desc.opacity;
          const rep = comp.addRepresentation(type, params);
          rep.setVisibility(desc.visible !== false);
        }
      } catch {}
    }
    this.stage.autoView();
  }
}
