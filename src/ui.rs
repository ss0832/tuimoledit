// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Screen layout.

use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Block, Clear, Paragraph, Wrap};
use ratatui::Frame as Screen;

use crate::app::App;
use crate::edit;
use crate::element;
use crate::mol::formula;
use crate::view::{self, Scene};

const SIDE: u16 = 34;

pub const HELP: &str = "\
NORMAL MODE   (a count repeats: 5j, 3a, 2u, 12G)
  h j k l, arrows   rotate          z Z     roll
  H J K L           move            + -     zoom
  f  0              fit / reset     s  gl   style / labels
  w b, Tab          next / previous atom
  gg G ^ $          first, last atom (12G: atom 12)
  ( )               previous / next molecule
  / ?  n N  *       search (Cl, C12, 12), again, same element
  Space, Enter      choose / let go (A B C D)      Esc  let all go
  [ ]  { }          change distance / angle / dihedral
  v  m              type the value / which atoms move

EDIT
  d c y + motion    delete, change element, yank
                    motions: w b ^ $ 0 gg G ( )   dd cc yy
                    objects: im (molecule)  is (group at cursor,
                    seen from the chosen neighbour)
  x  D  C  Y        delete atom, d$, c$, yy
  p                 paste the yanked atoms
  .                 repeat the last change
  u  Ctrl+R         undo / redo
  e  r  a  A        element, replace side, add H, fill H
  Delete            delete the chosen atoms
  i  gp             draw tool / pick what it places

FRAMES AND FILES
  < >               previous / next frame
  P  B              play / back and forth
  Ctrl+S  :w        save            q :q    quit
  F1  :help         this help

COMMANDS  (atoms count from 1; Tab completes, Up/Down recall)
  :w [FILE]  :w!  :wframe FILE  :wq  :x  :q!  :open FILE
  :12   :1,3delete   :%fillh   :.,+2element O   :5,$yank
  addresses: n  .  $  %  +n  -n
  :sel 1 2 3   :goto 5   :paste
  :element O [LIST]   :add me   :atom C x y z
  :fillh [all|LIST]   :delete 3-7,9
  :dist [a b] 1.5   :angle [a b c] 109.5
  :dihedral [a b c d] 60
  :replace ph   :pal oh   :fill on|off   :groups
BRIDGES AND LIGANDS
  :insert [linker]            into the bond A-B (default ch2)
  :contract [LIST] [linker]   remove the chosen linker (or swap it)
  :excise [LIST] [double|triple]
  :ligand [LIGAND ...]        metal = A, B C D = donors to remove
          geom=linear|trigonal|tetrahedral|square|tbp|octahedral
          vacant=N  metal=N  remove=LIST
          sites fill in order: octahedron 1-4 trans, square 1-3 trans
  :linkers  :ligands          list the names
PERIODIC CELL  (bonds, distances and edits use nearest images)
  :cell                       show;  :cell off  removes
  :cell a b c [alpha beta gamma]    or nine vector components
  :pbc on|off|ab              periodic directions
  :wrap  :unwrap              atoms into the cell / whole molecules
  :supercell 2 2 1
  :charge 1   :mult 2   :frame 10
VIEW COMMANDS
  :set style=ball|space|ascii   :set labels=full|element|number|none
  :set nocolor  :set noaxes  :set fps=15  :set bounce   (:set shows)
  :rotate x 30   :zoom 1.5   :fit   :reset   :play   :stop
";

/// Text from files must not carry terminal control sequences.
fn clean(s: &str) -> String {
    s.chars().filter(|c| !c.is_control()).collect()
}

/// A comment line without its `Lattice="..."` and `pbc="..."` entries.
fn without_cell(comment: &str) -> String {
    let mut words = Vec::new();
    let mut quoted = false;
    let mut skip = false;
    for word in comment.split_whitespace() {
        if !quoted {
            let key = word.split('=').next().unwrap_or("");
            skip = word.contains('=')
                && (key.eq_ignore_ascii_case("lattice") || key.eq_ignore_ascii_case("pbc"));
        }
        if word.matches('"').count() % 2 == 1 {
            quoted = !quoted;
        }
        if !skip {
            words.push(word);
        }
    }
    words.join(" ")
}

fn label(app: &App, i: usize) -> String {
    let z = app.frame().atoms.get(i).map_or(0, |a| a.z);
    format!("{}{}", element::symbol(z), i + 1)
}

fn side_panel(app: &App) -> Vec<Line<'static>> {
    let f = app.frame();
    let dim = Style::new().add_modifier(Modifier::DIM);
    let head = |s: &str| Line::styled(s.to_string(), Style::new().add_modifier(Modifier::BOLD));
    let mut out = vec![
        head(&formula(&f.atoms)),
        Line::from(format!(
            "{} atoms, {} bonds",
            f.atoms.len(),
            app.graph.bonds.len()
        )),
    ];
    if app.frames.len() > 1 {
        let play = if app.playing { "  playing" } else { "" };
        out.push(Line::from(format!(
            "frame {}/{}{play}",
            app.current + 1,
            app.frames.len()
        )));
    }
    if let Some((q, m)) = f.state {
        out.push(Line::from(format!("charge {q}, multiplicity {m}")));
    }
    if let Some(c) = &f.cell {
        let [a, b, c, ..] = crate::cell::parameters(c);
        out.push(Line::from(if f.lattice().is_some() {
            let along: String = ["a", "b", "c"]
                .iter()
                .zip(f.pbc)
                .filter_map(|(&n, p)| p.then_some(n))
                .collect();
            format!("periodic along {along}")
        } else {
            "cell (not periodic)".to_string()
        }));
        out.push(Line::styled(format!("{a:.3} x {b:.3} x {c:.3} A"), dim));
    }
    out.push(Line::default());
    out.push(Line::from(if app.draw {
        format!(
            "tool: draw {}{}",
            app.piece_name,
            if app.fill { " (+H)" } else { "" }
        )
    } else {
        "tool: choose".to_string()
    }));

    if let Some(a) = f.atoms.get(app.cursor) {
        out.push(Line::default());
        out.push(head(&format!("cursor {}", label(app, app.cursor))));
        out.push(Line::styled(
            format!("{:9.4} {:9.4} {:9.4}", a.pos.x, a.pos.y, a.pos.z),
            dim,
        ));
        let bonded: Vec<String> = app
            .graph
            .neighbors(app.cursor)
            .map(|j| label(app, j))
            .collect();
        if !bonded.is_empty() {
            out.push(Line::styled(format!("bonded: {}", bonded.join(" ")), dim));
        }
    }

    if !app.selection.is_empty() {
        out.push(Line::default());
        let names: Vec<String> = app
            .selection
            .iter()
            .zip(["A", "B", "C", "D"])
            .map(|(&i, l)| format!("{l}={}", label(app, i)))
            .collect();
        out.push(head(&names.join(" ")));
        if let Some(x) = edit::measure(f, &app.selection) {
            out.push(Line::from(match app.selection.len() {
                2 => format!("distance {x:.4} A"),
                3 => format!("angle {x:.2} deg"),
                _ => format!("dihedral {x:.2} deg"),
            }));
        }
        if let Some((_, mode)) = app.mode() {
            out.push(Line::styled(format!("moves: {mode} (m)"), dim));
        }
    }
    let comment = if f.cell.is_some() {
        // The cell is already described above.
        without_cell(&f.comment)
    } else {
        f.comment.clone()
    };
    if !comment.is_empty() {
        out.push(Line::default());
        out.push(Line::styled(clean(&comment), dim));
    }
    out
}

pub fn draw(screen: &mut Screen, app: &mut App) {
    let [main, status, hint] = Layout::vertical([
        Constraint::Min(3),
        Constraint::Length(1),
        Constraint::Length(1),
    ])
    .areas(screen.area());
    let side_width = if main.width >= 70 { SIDE } else { 0 };
    let [left, side] =
        Layout::horizontal([Constraint::Min(10), Constraint::Length(side_width)]).areas(main);

    let mark = if app.dirty { " [modified]" } else { "" };
    // A long name gives way, not the mark.
    let name = clean(&app.name);
    let room = usize::from(left.width).saturating_sub(17 + mark.len());
    let name = if Line::from(name.as_str()).width() > room {
        let mut short = String::new();
        for c in name.chars() {
            if Line::from(format!("{short}{c}...")).width() > room {
                break;
            }
            short.push(c);
        }
        short + "..."
    } else {
        name
    };
    let title = format!(" tuimoledit - {name}{mark} ");
    let block = Block::bordered().title(title);
    let area = block.inner(left);
    screen.render_widget(block, left);

    app.resized(area);
    if app.needs_fit && area.width > 0 && area.height > 0 {
        let f = &app.frames[app.current];
        app.camera.fit(f, app.look, area.width, area.height);
        // What fits a sliver of a window says nothing about a larger one.
        app.needs_fit = area.width < 8 || area.height < 4;
    }
    let (canvas, spots) = view::render(&scene(app), area.width, area.height);
    let buf = screen.buffer_mut();
    for row in 0..area.height {
        for col in 0..area.width {
            if let Some((ch, style)) = canvas.cell(col, row) {
                buf[(area.x + col, area.y + row)]
                    .set_char(ch)
                    .set_style(style);
            }
        }
    }
    app.spots = spots;

    if side_width > 0 {
        let panel = Paragraph::new(side_panel(app))
            .wrap(Wrap { trim: false })
            .block(Block::bordered());
        screen.render_widget(panel, side);
    }

    let color = match (app.color, app.error) {
        (true, true) => Color::Indexed(203),
        _ => Color::Reset,
    };
    screen.render_widget(
        Paragraph::new(Span::styled(clean(&app.message), Style::new().fg(color))),
        status,
    );

    match &app.prompt {
        Some(text) => {
            // Keep the end of a long line, where the cursor is, in view.
            // Widths are counted in columns: wide characters take two.
            let keep = (hint.width as usize).saturating_sub(2);
            let text = clean(text);
            let (mut from, mut width) = (text.len(), 0);
            for (at, c) in text.char_indices().rev() {
                let w = Line::from(c.to_string()).width();
                if width + w > keep {
                    break;
                }
                (from, width) = (at, width + w);
            }
            let (shown, width) = (&text[from..], width as u16);
            screen.render_widget(
                Paragraph::new(format!("{}{shown}", app.prompt_kind.sign())),
                hint,
            );
            let x = hint.x + 1 + width;
            screen.set_cursor_position((x.min(hint.right().saturating_sub(1)), hint.y));
        }
        None => {
            screen.render_widget(
                Paragraph::new(Span::styled(
                    " F1:help  ::command  /:search  d c y:edit  .:repeat  u:undo  q:quit",
                    Style::new().add_modifier(Modifier::DIM),
                )),
                hint,
            );
            // Unfinished keys, like vi's showcmd.
            let keys = app.vi.showcmd();
            let width = (keys.len() as u16 + 1).min(hint.width);
            let at = Rect::new(hint.right() - width, hint.y, width, 1);
            if !keys.is_empty() {
                screen.render_widget(Clear, at);
                screen.render_widget(Paragraph::new(keys), at);
            }
        }
    }

    if let Some(scroll) = &mut app.help {
        let area = screen.area();
        let width = 72.min(area.width);
        let lines = HELP.lines().count() as u16;
        let height = (lines + 2).min(area.height);
        *scroll = (*scroll).min(lines.saturating_sub(height.saturating_sub(2)));
        let popup = Rect::new(
            area.x + (area.width - width) / 2,
            area.y + (area.height - height) / 2,
            width,
            height,
        );
        screen.render_widget(Clear, popup);
        screen.render_widget(
            Paragraph::new(HELP)
                .scroll((*scroll, 0))
                .block(Block::bordered().title(" help (j/k g G scroll, any other key closes) ")),
            popup,
        );
    }
}

pub fn scene(app: &App) -> Scene<'_> {
    Scene {
        frame: app.frame(),
        graph: &app.graph,
        camera: &app.camera,
        look: app.look,
        labels: app.labels,
        color: app.color,
        axes: app.axes,
        selection: &app.selection,
        cursor: (app.natoms() > 0).then_some(app.cursor),
    }
}
