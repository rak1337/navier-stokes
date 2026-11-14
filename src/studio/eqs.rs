//! Typeset equations for the panels: `mathtex` draws each one once into a texture at the
//! screen's pixel density, and the texture is reused every frame.

use crate::mathtex::{Fonts, Node, Typesetter};
use eframe::egui::{self, Color32, ColorImage, TextureHandle, TextureOptions, Vec2};
use std::collections::HashMap;

pub struct Eqs {
    fonts: Option<Fonts>,
    cache: HashMap<(String, u32), (TextureHandle, Vec2)>,
}

impl Eqs {
    pub fn new() -> Self {
        Eqs { fonts: Fonts::load(), cache: HashMap::new() }
    }

    /// Show `node` at `size` points, tinted `colour`. `key` names the equation for the cache;
    /// `fallback` is plain text for systems without a serif font.
    pub fn show(&mut self, ui: &mut egui::Ui, key: &str, node: impl FnOnce() -> Node, size: f32, colour: Color32, fallback: &str) -> egui::Response {
        let Some(fonts) = &self.fonts else {
            return ui.label(egui::RichText::new(fallback).size(size).color(colour));
        };
        let ppp = ui.ctx().pixels_per_point();
        let px = (size * ppp).round() as u32;
        let entry = self.cache.entry((key.to_string(), px)).or_insert_with(|| {
            let ts = Typesetter { fonts, em: px as f32 };
            let n = node();
            let m = ts.measure(&n);
            let pad = 0.15 * px as f32;
            let w = (m.width + 2.0 * pad).ceil().max(1.0) as u32;
            let h = (m.ascent + m.descent + 2.0 * pad).ceil().max(1.0) as u32;
            let mut pm = tiny_skia::Pixmap::new(w, h).expect("pixmap");
            ts.draw(&mut pm, &n, pad, pad + m.ascent, tiny_skia::Color::WHITE, None, &mut Vec::new());
            let img = ColorImage::from_rgba_premultiplied([w as usize, h as usize], pm.data());
            let tex = ui.ctx().load_texture(format!("eq-{key}-{px}"), img, TextureOptions::LINEAR);
            (tex, Vec2::new(w as f32 / ppp, h as f32 / ppp))
        });
        ui.add(egui::Image::new((entry.0.id(), entry.1)).tint(colour))
    }

    /// The same, centred in the available width.
    pub fn centred(&mut self, ui: &mut egui::Ui, key: &str, node: impl FnOnce() -> Node, size: f32, colour: Color32, fallback: &str) {
        ui.vertical_centered(|ui| {
            self.show(ui, key, node, size, colour, fallback);
        });
    }
}
