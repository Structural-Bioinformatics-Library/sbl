export interface SelectionNormalizer {
  normalize(selection?: string): string | undefined;
}

export class TLCSelectionNormalizer implements SelectionNormalizer {
  normalize(selection?: string): string | undefined {
    if (!selection) return selection;
    // chain A or chain B -> :A or :B
    return selection.replace(/\bchain\s+([A-Za-z])\b/g, ':$1');
  }
}
