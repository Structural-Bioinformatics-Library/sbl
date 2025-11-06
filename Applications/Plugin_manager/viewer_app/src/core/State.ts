import type { Structure, RepresentationSpec, Preferences } from './types';

export class State {
  structures: Structure[] = [];
  representations: RepresentationSpec[] = [];
  preferences: Preferences = {};
}
