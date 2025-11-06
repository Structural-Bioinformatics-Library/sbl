type Handler<T> = (payload: T) => void;

export class EventBus {
  private handlers: Map<string, Handler<any>[]> = new Map();

  on<T = any>(event: string, handler: Handler<T>) {
    const list = this.handlers.get(event) || [];
    list.push(handler as Handler<any>);
    this.handlers.set(event, list);
  }

  off<T = any>(event: string, handler: Handler<T>) {
    const list = this.handlers.get(event) || [];
    this.handlers.set(event, list.filter(h => h !== handler));
  }

  emit<T = any>(event: string, payload: T) {
    const list = this.handlers.get(event) || [];
    list.forEach(h => {
      try { h(payload); } catch (e) { console.warn('Event handler error', event, e); }
    });
  }
}
