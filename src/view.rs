// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Orthographic camera and a depth-buffered terminal canvas.
//!
//! Every character cell holds 2 x 4 braille dots. Terminal cells are about
//! twice as tall as wide, so these dots are nearly square and are used as the
//! screen unit ("pixel") of the projection.

use ratatui::style::{Color, Modifier, Style};

use crate::element;
use crate::geom::{v3, Mat3, Vec3};
use crate::mol::{Frame, Graph};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Look {
    BallStick,
    Spacefill,
    Ascii,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Labels {
    ElementNumber,
    Element,
    Number,
    None,
}

#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub rot: Mat3,
    pub center: Vec3,
    /// Pixels per Angstrom.
    pub zoom: f64,
    pub pan: (f64, f64),
}

impl Default for Camera {
    fn default() -> Camera {
        Camera {
            rot: Mat3::IDENTITY,
            center: Vec3::default(),
            zoom: 12.0,
            pan: (0.0, 0.0),
        }
    }
}

impl Camera {
    /// Centre the structure and choose a zoom that shows all of it as it is
    /// oriented now.
    pub fn fit(&mut self, f: &Frame, look: Look, cols: u16, rows: u16) {
        self.pan = (0.0, 0.0);
        let mut points: Vec<Vec3> = f.atoms.iter().map(|a| a.pos).collect();
        if let Some(c) = f.cell {
            points.extend(cell_corners(&c));
        }
        if points.is_empty() {
            self.center = Vec3::default();
            self.zoom = 12.0;
            return;
        }
        let mut lo = points[0];
        let mut hi = points[0];
        for p in &points {
            lo = v3(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = v3(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        self.center = (lo + hi) * 0.5;
        let (x, y) = points.iter().fold((0.0f64, 0.0f64), |(x, y), &p| {
            let v = self.rot.apply(p - self.center);
            (x.max(v.x.abs()), y.max(v.y.abs()))
        });
        // Half the canvas in pixels, less a margin for labels.
        let (w, h) = (cols as f64 - 4.0, rows as f64 * 2.0 - 4.0);
        let pad = if look == Look::Spacefill { 1.8 } else { 0.4 };
        // Any spread is brought into view, however small that makes it.
        self.zoom = (w / (x + pad)).min(h / (y + pad)).clamp(1e-6, 24.0);
    }

    /// Pixel position and depth (larger is nearer to the viewer).
    pub fn project(&self, p: Vec3, cols: u16, rows: u16) -> (f64, f64, f64) {
        let v = self.rot.apply(p - self.center);
        (
            cols as f64 + self.pan.0 + v.x * self.zoom,
            rows as f64 * 2.0 + self.pan.1 - v.y * self.zoom,
            v.z,
        )
    }

    /// The point drawn in cell (col, row) at the given depth.
    pub fn unproject(&self, col: u16, row: u16, depth: f64, cols: u16, rows: u16) -> Vec3 {
        let x = col as f64 * 2.0 + 1.0 - cols as f64 - self.pan.0;
        let y = row as f64 * 4.0 + 2.0 - rows as f64 * 2.0 - self.pan.1;
        self.rot
            .apply_transpose(v3(x / self.zoom, -y / self.zoom, depth))
            + self.center
    }
}

fn cell_corners(c: &[Vec3; 3]) -> [Vec3; 8] {
    std::array::from_fn(|i| {
        let mut p = Vec3::default();
        for (k, &edge) in c.iter().enumerate() {
            if i & (1 << k) != 0 {
                p = p + edge;
            }
        }
        p
    })
}

#[derive(Clone, Copy)]
struct Dots {
    mask: u8,
    color: Color,
    depth: f64,
}

#[derive(Clone, Copy)]
pub struct Glyph {
    pub ch: char,
    pub style: Style,
    depth: f64,
}

pub struct Canvas {
    pub cols: u16,
    pub rows: u16,
    dots: Vec<Dots>,
    glyphs: Vec<Option<Glyph>>,
    pixel_depth: Vec<f64>,
}

const BITS: [[u8; 2]; 4] = [[0x01, 0x08], [0x02, 0x10], [0x04, 0x20], [0x40, 0x80]];

impl Canvas {
    pub fn new(cols: u16, rows: u16) -> Canvas {
        let n = cols as usize * rows as usize;
        Canvas {
            cols,
            rows,
            dots: vec![
                Dots {
                    mask: 0,
                    color: Color::Reset,
                    depth: f64::MIN
                };
                n
            ],
            glyphs: vec![None; n],
            pixel_depth: vec![f64::MIN; n * 8],
        }
    }

    fn dot(&mut self, x: i64, y: i64, depth: f64, color: Color) {
        let (w, h) = (self.cols as i64 * 2, self.rows as i64 * 4);
        if x < 0 || y < 0 || x >= w || y >= h {
            return;
        }
        let cell = (y / 4 * self.cols as i64 + x / 2) as usize;
        let d = &mut self.dots[cell];
        d.mask |= BITS[(y % 4) as usize][(x % 2) as usize];
        if depth > d.depth {
            d.depth = depth;
            d.color = color;
        }
    }

    fn glyph(&mut self, col: i64, row: i64, ch: char, style: Style, depth: f64) {
        if col < 0 || row < 0 || col >= self.cols as i64 || row >= self.rows as i64 {
            return;
        }
        let slot = &mut self.glyphs[(row * self.cols as i64 + col) as usize];
        if slot.is_none_or(|g| depth > g.depth) {
            *slot = Some(Glyph { ch, style, depth });
        }
    }

    /// Character and style of a cell, `None` if it is empty.
    pub fn cell(&self, col: u16, row: u16) -> Option<(char, Style)> {
        let i = row as usize * self.cols as usize + col as usize;
        if let Some(g) = self.glyphs[i] {
            return Some((g.ch, g.style));
        }
        let d = self.dots[i];
        (d.mask != 0).then(|| {
            (
                char::from_u32(0x2800 + d.mask as u32).unwrap_or(' '),
                Style::new().fg(d.color),
            )
        })
    }

    pub fn to_text(&self) -> String {
        let mut s = String::new();
        for row in 0..self.rows {
            let line: String = (0..self.cols)
                .map(|col| self.cell(col, row).map_or(' ', |(c, _)| c))
                .collect();
            s.push_str(line.trim_end());
            s.push('\n');
        }
        s
    }

    /// Clip a segment to the canvas so that far-away atoms cost nothing.
    fn clip(&self, a: (f64, f64), b: (f64, f64)) -> Option<(f64, f64)> {
        let (mut t0, mut t1) = (0.0f64, 1.0f64);
        let (w, h) = (self.cols as f64 * 2.0, self.rows as f64 * 4.0);
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        for (p, q) in [
            (-dx, a.0 + 1.0),
            (dx, w - a.0),
            (-dy, a.1 + 1.0),
            (dy, h - a.1),
        ] {
            if p == 0.0 {
                if q < 0.0 {
                    return None;
                }
            } else if p < 0.0 {
                t0 = t0.max(q / p);
            } else {
                t1 = t1.min(q / p);
            }
        }
        (t0 <= t1).then_some((t0, t1))
    }

    fn line(&mut self, a: (f64, f64, f64), b: (f64, f64, f64), colors: (Color, Color)) {
        let Some((t0, t1)) = self.clip((a.0, a.1), (b.0, b.1)) else {
            return;
        };
        let len = (b.0 - a.0).abs().max((b.1 - a.1).abs()) * (t1 - t0);
        let steps = len.ceil().max(1.0) as usize;
        for s in 0..=steps {
            let t = t0 + (t1 - t0) * s as f64 / steps as f64;
            let color = if t < 0.5 { colors.0 } else { colors.1 };
            self.dot(
                (a.0 + (b.0 - a.0) * t).floor() as i64,
                (a.1 + (b.1 - a.1) * t).floor() as i64,
                a.2 + (b.2 - a.2) * t,
                color,
            );
        }
    }

    fn ascii_line(&mut self, a: (f64, f64, f64), b: (f64, f64, f64), colors: (Color, Color)) {
        let Some((t0, t1)) = self.clip((a.0, a.1), (b.0, b.1)) else {
            return;
        };
        let (dx, dy) = ((b.0 - a.0) / 2.0, (b.1 - a.1) / 4.0);
        let ch = if dx.abs() > dy.abs() * 4.0 {
            '-'
        } else if dy.abs() > dx.abs() {
            '|'
        } else if dx * dy > 0.0 {
            '\\'
        } else {
            '/'
        };
        let steps = (dx.abs().max(dy.abs()) * (t1 - t0)).ceil().max(1.0) as usize;
        for s in 0..=steps {
            let t = t0 + (t1 - t0) * s as f64 / steps as f64;
            let color = if t < 0.5 { colors.0 } else { colors.1 };
            self.glyph(
                ((a.0 + (b.0 - a.0) * t) / 2.0).floor() as i64,
                ((a.1 + (b.1 - a.1) * t) / 4.0).floor() as i64,
                ch,
                Style::new().fg(color),
                a.2 + (b.2 - a.2) * t,
            );
        }
    }

    /// A shaded sphere: dot density follows the light on the surface.
    fn sphere(&mut self, c: (f64, f64, f64), radius: f64, zoom: f64, color: Color) {
        const BAYER: [[f64; 4]; 4] = [
            [0.0, 8.0, 2.0, 10.0],
            [12.0, 4.0, 14.0, 6.0],
            [3.0, 11.0, 1.0, 9.0],
            [15.0, 7.0, 13.0, 5.0],
        ];
        let (w, h) = (self.cols as i64 * 2, self.rows as i64 * 4);
        let x0 = ((c.0 - radius).floor() as i64).max(0);
        let x1 = ((c.0 + radius).ceil() as i64).min(w - 1);
        let y0 = ((c.1 - radius).floor() as i64).max(0);
        let y1 = ((c.1 + radius).ceil() as i64).min(h - 1);
        for y in y0..=y1 {
            for x in x0..=x1 {
                let nx = (x as f64 + 0.5 - c.0) / radius;
                let ny = -(y as f64 + 0.5 - c.1) / radius;
                let r2 = nx * nx + ny * ny;
                if r2 > 1.0 {
                    continue;
                }
                let nz = (1.0 - r2).sqrt();
                let depth = c.2 + nz * radius / zoom;
                let p = (y * w + x) as usize;
                if depth <= self.pixel_depth[p] {
                    continue;
                }
                self.pixel_depth[p] = depth;
                let light = (-0.4 * nx + 0.5 * ny + 0.77 * nz).max(0.0);
                let threshold = (BAYER[(y % 4) as usize][(x % 4) as usize] + 0.5) / 16.0;
                // A dark rim keeps neighbouring spheres apart.
                let lit = nz > 0.4 && light * 0.85 > threshold;
                let cell = (y / 4 * self.cols as i64 + x / 2) as usize;
                let bit = BITS[(y % 4) as usize][(x % 2) as usize];
                let d = &mut self.dots[cell];
                if lit {
                    d.mask |= bit;
                } else {
                    d.mask &= !bit;
                }
                if depth >= d.depth {
                    d.depth = depth;
                    d.color = color;
                }
            }
        }
    }
}

/// Draw the directions of x, y and z, as they are seen now, over the lower
/// left corner.
fn axis_indicator(canvas: &mut Canvas, cam: &Camera, look: Look, color: bool) {
    let (cols, rows) = (canvas.cols, canvas.rows);
    if cols < 20 || rows < 8 {
        return;
    }
    // Arm length in pixels, smaller on small screens.
    let arm = if rows < 16 { 6.0 } else { 9.0 };
    let reach = arm + 4.0;
    let origin = (reach + 2.0, f64::from(rows) * 4.0 - reach - 1.0);
    let mut axes = [
        ('x', v3(1.0, 0.0, 0.0), Color::Indexed(196)),
        ('y', v3(0.0, 1.0, 0.0), Color::Indexed(40)),
        ('z', v3(0.0, 0.0, 1.0), Color::Indexed(33)),
    ]
    .map(|(name, unit, c)| {
        let c = if color { c } else { Color::Reset };
        (name, cam.rot.apply(unit), c)
    });
    // Far ones first, so that the nearer ones are on top.
    axes.sort_by(|a, b| a.1.z.total_cmp(&b.1.z));

    let mut over = Canvas::new(cols, rows);
    let start = (origin.0, origin.1, 0.0);
    for (_, v, c) in axes {
        let tip = (origin.0 + v.x * arm, origin.1 - v.y * arm, v.z);
        if look == Look::Ascii {
            over.ascii_line(start, tip, (c, c));
        } else {
            over.line(start, tip, (c, c));
        }
    }
    for (name, v, c) in axes {
        let col = ((origin.0 + v.x * reach) / 2.0).floor() as i64;
        let row = ((origin.1 - v.y * reach) / 4.0).floor() as i64;
        let style = Style::new().fg(c).add_modifier(Modifier::BOLD);
        over.glyph(col, row, name, style, 10.0 + v.z);
    }
    // Whatever the indicator touches replaces what was there.
    for i in 0..over.dots.len() {
        if over.glyphs[i].is_some() {
            canvas.glyphs[i] = over.glyphs[i];
        } else if over.dots[i].mask != 0 {
            canvas.glyphs[i] = None;
            canvas.dots[i] = over.dots[i];
        }
    }
}

pub fn element_color(z: u8, color: bool) -> Color {
    if !color {
        return Color::Reset;
    }
    match z {
        // Reset keeps hydrogen visible on light and dark terminals.
        1 => Color::Reset,
        5 => Color::Indexed(216),
        6 => Color::Indexed(245),
        7 => Color::Indexed(33),
        8 => Color::Indexed(196),
        9 | 17 => Color::Indexed(40),
        15 => Color::Indexed(208),
        16 => Color::Indexed(178),
        35 => Color::Indexed(130),
        53 => Color::Indexed(129),
        z if element::is_metal(z) => Color::Indexed(73),
        _ => Color::Indexed(175),
    }
}

/// Where the atoms ended up, for mouse picking.
#[derive(Clone, Copy, Debug)]
pub struct Spot {
    pub col: i64,
    pub row: i64,
    /// Columns covered by the label (inclusive).
    pub span: (i64, i64),
    pub depth: f64,
}

pub struct Scene<'a> {
    pub frame: &'a Frame,
    pub graph: &'a Graph,
    pub camera: &'a Camera,
    pub look: Look,
    pub labels: Labels,
    pub color: bool,
    pub axes: bool,
    pub selection: &'a [usize],
    pub cursor: Option<usize>,
}

pub fn render(s: &Scene, cols: u16, rows: u16) -> (Canvas, Vec<Spot>) {
    let mut canvas = Canvas::new(cols, rows);
    if cols == 0 || rows == 0 {
        return (canvas, Vec::new());
    }
    let cam = s.camera;
    let pos: Vec<(f64, f64, f64)> = s
        .frame
        .atoms
        .iter()
        .map(|a| cam.project(a.pos, cols, rows))
        .collect();
    let (near, far) = pos
        .iter()
        .fold((f64::MIN, f64::MAX), |(n, f), p| (n.max(p.2), f.min(p.2)));
    // Atoms in the back third are dimmed.
    let is_back = |d: f64| near - far > 1.5 && d < far + (near - far) / 3.0;

    if let Some(cell) = &s.frame.cell {
        let c = cell_corners(cell).map(|p| cam.project(p, cols, rows));
        let color = if s.color {
            Color::Indexed(240)
        } else {
            Color::Reset
        };
        for i in 0..8 {
            for k in [1, 2, 4] {
                if i & k == 0 {
                    // Edges sit behind the atoms.
                    let back = |p: (f64, f64, f64)| (p.0, p.1, p.2 - 1e6);
                    canvas.line(back(c[i]), back(c[i | k]), (color, color));
                }
            }
        }
    }

    if s.look == Look::Spacefill {
        for (a, &p) in s.frame.atoms.iter().zip(&pos) {
            let r = element::vdw_radius(a.z) * cam.zoom;
            canvas.sphere(p, r.max(1.0), cam.zoom, element_color(a.z, s.color));
        }
    } else {
        let lattice = s.frame.lattice();
        // A bond through the boundary is drawn as two halves, one from each
        // atom towards the other's image.
        let segments = s.graph.bonds.iter().flat_map(|b| {
            let (ci, cj) = (
                element_color(s.frame.atoms[b.i].z, s.color),
                element_color(s.frame.atoms[b.j].z, s.color),
            );
            match lattice {
                Some(l) if b.shift != [0; 3] => {
                    let (pi, pj) = (s.frame.atoms[b.i].pos, s.frame.atoms[b.j].pos);
                    let half = (pj + l.translation(b.shift) - pi) * 0.5;
                    let out = cam.project(pi + half, cols, rows);
                    let back = cam.project(pj - half, cols, rows);
                    [
                        Some((pos[b.i], out, (ci, ci), b.order)),
                        Some((pos[b.j], back, (cj, cj), b.order)),
                    ]
                }
                _ => [Some((pos[b.i], pos[b.j], (ci, cj), b.order)), None],
            }
        });
        for (a, c, colors, order) in segments.flatten() {
            if s.look == Look::Ascii {
                canvas.ascii_line(a, c, colors);
                continue;
            }
            let (dx, dy) = (c.0 - a.0, c.1 - a.1);
            let len = dx.hypot(dy).max(1e-9);
            // Multiple bonds are parallel lines when there is room for them.
            let offsets: &[f64] = match order {
                o if o >= 2.9 && cam.zoom > 9.0 => &[-2.2, 0.0, 2.2],
                o if o >= 1.9 && cam.zoom > 9.0 => &[-1.4, 1.4],
                _ => &[0.0],
            };
            for &off in offsets {
                let (ox, oy) = (-dy / len * off, dx / len * off);
                canvas.line((a.0 + ox, a.1 + oy, a.2), (c.0 + ox, c.1 + oy, c.2), colors);
            }
        }
    }

    let mut spots: Vec<Spot> = pos
        .iter()
        .map(|p| {
            let col = (p.0 / 2.0).floor() as i64;
            Spot {
                col,
                row: (p.1 / 4.0).floor() as i64,
                span: (col, col),
                depth: p.2,
            }
        })
        .collect();

    // Chosen atoms take their cells first, then the others from near to far.
    let mut order: Vec<usize> = (0..pos.len()).collect();
    let rank = |i: usize| {
        if s.cursor == Some(i) {
            0
        } else if s.selection.contains(&i) {
            1
        } else {
            2
        }
    };
    order.sort_by(|&i, &j| rank(i).cmp(&rank(j)).then(pos[j].2.total_cmp(&pos[i].2)));

    let mut taken = vec![false; cols as usize * rows as usize];
    for i in order {
        let atom = &s.frame.atoms[i];
        let symbol = element::symbol(atom.z);
        let chosen = s.selection.iter().position(|&x| x == i);
        let marked = chosen.is_some() || s.cursor == Some(i);
        let mut label = match s.labels {
            Labels::ElementNumber => format!("{symbol}{}", i + 1),
            Labels::Element => symbol.to_string(),
            Labels::Number => (i + 1).to_string(),
            Labels::None if marked => symbol.to_string(),
            // Bonds already show where bonded atoms are.
            Labels::None if s.look == Look::Spacefill || s.graph.degree(i) > 0 => continue,
            Labels::None => "o".to_string(),
        };
        let mut short = symbol.to_string();
        if let Some(k) = chosen {
            let letter = ['A', 'B', 'C', 'D'][k.min(3)];
            label = format!("{letter}:{label}");
            short = format!("{letter}:{short}");
        }

        let spot = spots[i];
        if spot.row < 0 || spot.row >= rows as i64 {
            continue;
        }
        let free = |text: &str| {
            let start = spot.col - (text.len() as i64 - 1) / 2;
            let cells = start..start + text.len() as i64;
            let ok = cells.clone().all(|c| {
                c < 0 || c >= cols as i64 || !taken[(spot.row * cols as i64 + c) as usize]
            });
            ok.then_some(start)
        };
        let (text, start) = if let Some(start) = free(&label) {
            (label, start)
        } else if let Some(start) = free(&short) {
            (short, start)
        } else {
            continue;
        };

        let mut style = Style::new()
            .fg(element_color(atom.z, s.color))
            .add_modifier(Modifier::BOLD);
        if chosen.is_some() {
            style = style.add_modifier(Modifier::REVERSED);
        } else if is_back(spot.depth) {
            style = style
                .remove_modifier(Modifier::BOLD)
                .add_modifier(Modifier::DIM);
        }
        if s.cursor == Some(i) {
            style = style.add_modifier(Modifier::UNDERLINED);
        }
        for (k, ch) in text.chars().enumerate() {
            let c = start + k as i64;
            if c >= 0 && c < cols as i64 {
                taken[(spot.row * cols as i64 + c) as usize] = true;
                canvas.glyph(c, spot.row, ch, style, f64::MAX);
            }
        }
        spots[i].span = (start, start + text.len() as i64 - 1);
    }
    if s.axes {
        axis_indicator(&mut canvas, cam, s.look, s.color);
    }
    (canvas, spots)
}

/// The atom under a click: the nearest to the viewer among the closest labels.
pub fn pick(spots: &[Spot], col: u16, row: u16) -> Option<usize> {
    let (col, row) = (col as i64, row as i64);
    spots
        .iter()
        .enumerate()
        .filter_map(|(i, s)| {
            let dx = (s.span.0 - col).max(col - s.span.1).max(0);
            let dist = dx + 2 * (s.row - row).abs();
            (dist <= 2).then_some((dist, -s.depth, i))
        })
        .min_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)))
        .map(|(_, _, i)| i)
}
