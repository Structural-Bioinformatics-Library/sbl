import type { RepresentationSpec } from './types';

export class RepresentationFactory {
  toNGLParams(spec: RepresentationSpec) {
    const params: any = {};
    if (spec.selection) params.sele = spec.selection;
    if (spec.colorScheme) params.colorScheme = spec.colorScheme;
    if ((spec.type === 'spacefill' || spec.type === 'ball+stick') && spec.radiusScale != null) {
      params.radiusScale = spec.radiusScale;
    }
    if (spec.opacity != null) params.opacity = spec.opacity;
    if (spec.color) params.color = spec.color;
    // Default material feel
    params.roughness = 0.4;
    params.metalness = 0.0;
    return params;
  }
}
