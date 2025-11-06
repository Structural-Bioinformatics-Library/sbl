import type { RepresentationSpec, StructureDescriptor } from '../core/types';
import { RepresentationFactory } from '../core/RepresentationFactory';
import { StageFacade } from '../core/StageFacade';
import { SelectionNormalizer, TLCSelectionNormalizer } from '../core/SelectionNormalizer';

export class RepresentationService {
  private factory = new RepresentationFactory();
  private normalizer: SelectionNormalizer = new TLCSelectionNormalizer();

  constructor(private stage: StageFacade) {}

  apply(structures: Array<string | StructureDescriptor>, specs: RepresentationSpec[]) {
    const names = structures.map(s => typeof s === 'string' ? s : s.file);
    specs.forEach(spec => {
      try {
        const compIndex = Math.max(0, names.indexOf(spec.structure));
        const comp = this.stage.getComponent(compIndex);
        if (!comp) return;
        const normSel = this.normalizer.normalize(spec.selection);
        const params = this.factory.toNGLParams({ ...spec, selection: normSel });
        comp.addRepresentation(spec.type || 'licorice', params);
      } catch (e) { console.warn('Failed to apply rep', spec, e); }
    });
    this.stage.autoView();
  }
}
