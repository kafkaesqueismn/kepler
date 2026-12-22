//! Orbital mechanics from first principles.
//!
//! Bodies carry `mu = G * mass` rather than mass. Spacecraft tracking measures the product GM to
//! about ten digits, while G alone is known to about five, so using mu keeps that precision.
//! Units are the caller's choice as long as they agree: km, s and km^3/s^2 for the solar system,
//! or G = 1 units for the theoretical problems.

pub mod barnes_hut;
pub mod chaos;
pub mod gravity;
pub mod integrator;
pub mod lambert;
pub mod orbit;
pub mod solar;
pub mod system;
pub mod vec3;

pub use gravity::{Direct, Gravity};
pub use integrator::{Method, Stepper};
pub use system::System;
pub use vec3::Vec3;
