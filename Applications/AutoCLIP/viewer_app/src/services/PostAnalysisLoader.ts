import type { PostAnalysisView } from '../core/types';
import { safeFetch } from './utils';

export class PostAnalysisLoader {
  async loadFirstView(viewPath = '1.json'): Promise<PostAnalysisView | null> {
    const data = await safeFetch(viewPath);
    if (data && data.structures) {
      // Ensure representations array exists
      if (!Array.isArray(data.representations)) data.representations = [];
      return data as PostAnalysisView;
    }
    return null;
  }
}
