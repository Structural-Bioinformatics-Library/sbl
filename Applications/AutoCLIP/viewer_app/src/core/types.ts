export type Structure = { name: string; file: string };
export type StructureDescriptor = {
  file: string;
  name?: string;
  rep?: string;                // e.g., 'cartoon', 'backbone', 'licorice', 'spacefill'
  selection?: string;          // selection string for initial rep
  colorScheme?: string;        // e.g., 'chainname', 'residueindex', 'element', 'uniform'
  color?: string;              // hex like '#ff0000' used when colorScheme==='uniform'
  opacity?: number;            // 0..1
  visible?: boolean;           // initial visibility
};
export type RepresentationSpec = {
  structure: string;
  type: string;
  selection?: string;
  colorScheme?: string;
  color?: string;
  radiusScale?: number;
  opacity?: number;
};
export type Preferences = { chainsVisibleByDefault?: boolean };
export type PostAnalysisView = { structures: Array<string | StructureDescriptor>; representations: RepresentationSpec[]; preferences?: Preferences };

export class ViewerError extends Error { constructor(msg: string){ super(msg); this.name = 'ViewerError'; } }
