import { StageFacade } from '../core/StageFacade';
import { StructureService } from '../services/StructureService';
import { PostAnalysisLoader } from '../services/PostAnalysisLoader';
import { RepresentationService } from '../services/RepresentationService';
import { Presenter } from '../ui/Presenter';
import { GraphicsService } from '../services/GraphicsService';
import { discoverViewJsonPath } from '../services/ViewDiscovery';

async function main() {
  const stage = new StageFacade('viewport');
  const structures = new StructureService(stage);
  const loader = new PostAnalysisLoader();
  const reps = new RepresentationService(stage);
  const graphics = new GraphicsService(stage);
  const presenter = new Presenter(stage, structures, loader, reps, graphics);
  const viewPath = (await discoverViewJsonPath()) || '1.json';
  await presenter.init(viewPath);
}

main();
