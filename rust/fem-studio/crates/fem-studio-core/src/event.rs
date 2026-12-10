//! Typed change notifications shared by the workspaces.
//!
//! The bus is a small broadcast channel over `crossbeam-channel`: every
//! [`EventBus::subscribe`] call gets its own receiver and every published
//! event is cloned into all of them. A subscriber that has been dropped is
//! removed on the next publish instead of failing it.

use crossbeam_channel::{Receiver, Sender, unbounded};
use std::sync::Mutex;

/// Something that happened to the shared document.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Event {
    /// The parametric geometry was rebuilt.
    GeometryChanged,
    /// The selected face changed (`None` clears the selection).
    SelectionChanged { face: Option<usize> },
    /// A study in the document was edited.
    StudyChanged { index: usize },
    /// The sidecar answered a study run.
    ResultReceived { study: usize, status: String },
}

#[derive(Default)]
pub struct EventBus {
    subscribers: Mutex<Vec<Sender<Event>>>,
}

impl EventBus {
    pub fn new() -> Self {
        Self::default()
    }

    /// Registers a new subscriber. The receiver sees every event published
    /// after this call; there is no replay of older events.
    pub fn subscribe(&self) -> Receiver<Event> {
        let (sender, receiver) = unbounded();
        self.subscribers
            .lock()
            .expect("event bus subscribers lock poisoned")
            .push(sender);
        receiver
    }

    /// Sends an event to every live subscriber.
    pub fn publish(&self, event: Event) {
        let mut subscribers = self
            .subscribers
            .lock()
            .expect("event bus subscribers lock poisoned");
        subscribers.retain(|sender| sender.send(event.clone()).is_ok());
    }

    pub fn subscriber_count(&self) -> usize {
        self.subscribers
            .lock()
            .expect("event bus subscribers lock poisoned")
            .len()
    }
}

/// Drains everything a receiver has queued up, without blocking.
pub fn drain(receiver: &Receiver<Event>) -> Vec<Event> {
    let mut events = Vec::new();
    while let Ok(event) = receiver.try_recv() {
        events.push(event);
    }
    events
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn events_are_broadcast_to_every_subscriber() {
        let bus = EventBus::new();
        let first = bus.subscribe();
        let second = bus.subscribe();
        assert_eq!(bus.subscriber_count(), 2);

        bus.publish(Event::GeometryChanged);
        bus.publish(Event::SelectionChanged { face: Some(3) });

        assert_eq!(
            drain(&first),
            [
                Event::GeometryChanged,
                Event::SelectionChanged { face: Some(3) }
            ]
        );
        assert_eq!(
            drain(&second),
            [
                Event::GeometryChanged,
                Event::SelectionChanged { face: Some(3) }
            ]
        );
    }

    #[test]
    fn a_dropped_subscriber_is_removed_without_failing_the_publish() {
        let bus = EventBus::new();
        let kept = bus.subscribe();
        drop(bus.subscribe());
        assert_eq!(bus.subscriber_count(), 2);

        bus.publish(Event::StudyChanged { index: 1 });

        assert_eq!(bus.subscriber_count(), 1);
        assert_eq!(drain(&kept), [Event::StudyChanged { index: 1 }]);
    }

    #[test]
    fn publishing_without_subscribers_is_a_no_op() {
        let bus = EventBus::new();
        bus.publish(Event::ResultReceived {
            study: 0,
            status: "done".to_owned(),
        });
        assert_eq!(bus.subscriber_count(), 0);
    }

    #[test]
    fn drain_stops_on_an_empty_channel() {
        let bus = EventBus::new();
        let receiver = bus.subscribe();
        assert!(drain(&receiver).is_empty());
        bus.publish(Event::GeometryChanged);
        assert_eq!(drain(&receiver), [Event::GeometryChanged]);
        assert!(drain(&receiver).is_empty());
    }
}
