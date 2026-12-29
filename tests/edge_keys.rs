#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Normal-mode keys, the prompts and completion.

mod common;

use common::{app, press, sane, COMPLEX, ETHANE, PERIODIC, WATER};
use tuimoledit::app::App;

macro_rules! keys {
    ($($name:ident: $start:expr, $keys:expr, $a:ident => $check:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut app = app($start);
            press(&mut app, $keys);
            sane(&app);
            let $a: &App = &app;
            $check;
        }
    )*};
}

fn atoms(a: &App, n: usize) {
    assert_eq!(a.natoms(), n, "{}", a.message);
}

fn at(a: &App, cursor: usize) {
    assert_eq!(a.cursor, cursor, "{}", a.message);
}

keys! {
    w_next: ETHANE, "w", a => at(a, 1);
    w_count: ETHANE, "5w", a => at(a, 5);
    w_wraps: ETHANE, "9w", a => at(a, 1);
    b_wraps: ETHANE, "b", a => at(a, 7);
    tab_and_backtab: ETHANE, "<Tab><Tab><STab>", a => at(a, 1);
    big_g_last: ETHANE, "G", a => at(a, 7);
    count_g: ETHANE, "3G", a => at(a, 2);
    count_g_beyond: ETHANE, "99999999999999999999G", a => at(a, 7);
    gg_first: ETHANE, "Ggg", a => at(a, 0);
    count_gg: ETHANE, "4gg", a => at(a, 3);
    dollar_and_caret: ETHANE, "$^$", a => at(a, 7);
    molecules_forward: PERIODIC, ")", a => at(a, 2);
    molecules_back_wraps: PERIODIC, "(", a => at(a, 2);
    molecules_count: PERIODIC, "2)", a => at(a, 0);
    x_deletes: WATER, "x", a => atoms(a, 2);
    x_count: ETHANE, "3x", a => atoms(a, 5);
    x_count_beyond: WATER, "100x", a => atoms(a, 0);
    dd: WATER, "dd", a => atoms(a, 2);
    dw: ETHANE, "d2w", a => atoms(a, 6);
    counts_multiply: ETHANE, "2d3w", a => atoms(a, 2);
    d_dollar: ETHANE, "3Gd$", a => atoms(a, 2);
    big_d: ETHANE, "3GD", a => atoms(a, 2);
    d_caret: ETHANE, "3Gd0", a => atoms(a, 6);
    d_b: ETHANE, "Gd2b", a => atoms(a, 6);
    d_big_g: ETHANE, "7GdG", a => atoms(a, 6);
    d_gg: ETHANE, "2Gdgg", a => atoms(a, 6);
    d_molecule: PERIODIC, "dim", a => atoms(a, 2);
    d_next_molecule: PERIODIC, "d)", a => atoms(a, 2);
    d_side: ETHANE, " wdis", a => atoms(a, 4);
    d_side_of_leaf: ETHANE, "Gdis", a => atoms(a, 7);
    d_side_ambiguous: ETHANE, "wdis", a => { atoms(a, 8); assert!(a.error); };
    d_bad_motion: WATER, "dq", a => { atoms(a, 3); assert!(a.error); };
    d_esc_cancels: WATER, "d<Esc>w", a => { atoms(a, 3); at(a, 1); };
    object_esc_cancels_silently: WATER, "di<Esc>", a => { atoms(a, 3); assert!(!a.error); };
    g_unknown: WATER, "gz", a => assert!(a.error);
    showcmd: WATER, "2d", a => assert_eq!(a.vi.showcmd(), "2d");
    dot_repeats_delete: ETHANE, "x.", a => atoms(a, 6);
    dot_with_count: ETHANE, "x3.", a => atoms(a, 4);
    dot_without_change: ETHANE, ".", a => atoms(a, 8);
    dot_repeats_element: WATER, "eS<CR>w.", a => assert_eq!(a.frame().atoms[1].z, 16);
    dot_runs_out: WATER, "x99999.", a => atoms(a, 0);
    u_undoes: WATER, "xu", a => { atoms(a, 3); assert!(!a.dirty); };
    u_count: ETHANE, "xx2u", a => atoms(a, 8);
    ctrl_r_redoes: WATER, "xu<C-r>", a => atoms(a, 2);
    ctrl_z_undoes: WATER, "x<C-z>", a => atoms(a, 3);
    ctrl_y_redoes: WATER, "x<C-z><C-y>", a => atoms(a, 2);
    u_nothing: WATER, "99999u", a => atoms(a, 3);
    yank_paste: WATER, "yim p", a => atoms(a, 6);
    yy_p: WATER, "yyp", a => atoms(a, 4);
    big_y_counted_paste: WATER, "Y3p", a => atoms(a, 6);
    p_without_yank: WATER, "p", a => assert!(a.error);
    change_element: WATER, "ccS<CR>", a => assert_eq!(a.frame().atoms[0].z, 16);
    change_to_end: WATER, "wCF<CR>", a => assert_eq!(a.frame().atoms[2].z, 9);
    change_cancelled: WATER, "cc<Esc>", a => assert_eq!(a.frame().atoms[0].z, 8);
    star_same_element: WATER, "w*", a => at(a, 2);
    n_after_search: ETHANE, "/H<CR>n", a => at(a, 3);
    big_n_reverses: ETHANE, "/H<CR>nN", a => at(a, 2);
    search_backward: ETHANE, "?C<CR>", a => at(a, 1);
    search_label: ETHANE, "/H5<CR>", a => at(a, 4);
    search_number: ETHANE, "/6<CR>", a => at(a, 5);
    search_count: ETHANE, "/H<CR>3n", a => at(a, 5);
    search_empty_repeats: ETHANE, "/H<CR>/<CR>", a => at(a, 3);
    search_missing: WATER, "/Fe<CR>", a => { assert!(a.error); at(a, 0); };
    search_bad: WATER, "/zz<CR>", a => assert!(a.error);
    n_without_search: WATER, "n", a => assert!(a.error);
    space_chooses: WATER, " ", a => assert_eq!(a.selection, [0]);
    space_lets_go: WATER, "  ", a => assert!(a.selection.is_empty());
    enter_chooses: WATER, "<CR>w<CR>", a => assert_eq!(a.selection, [0, 1]);
    fifth_choice_drops_first: ETHANE, " w w w w ", a => assert_eq!(a.selection, [1, 2, 3, 4]);
    esc_lets_all_go: WATER, " w <Esc>", a => assert!(a.selection.is_empty());
    nudge_distance: WATER, " w ]", a => assert!((tuimoledit::edit::measure(a.frame(), &a.selection).unwrap() - 1.01).abs() < 1e-6);
    nudge_count: WATER, " w 4[", a => assert!((tuimoledit::edit::measure(a.frame(), &a.selection).unwrap() - 0.76).abs() < 1e-6);
    nudge_floor: WATER, " w 999{", a => assert!((tuimoledit::edit::measure(a.frame(), &a.selection).unwrap() - 0.1).abs() < 1e-6);
    nudge_angle_ceiling: WATER, "w w<STab><STab> w w 999}", a => assert!(a.natoms() == 3);
    nudge_unchosen: WATER, "]", a => assert!(a.error);
    value_prompt: WATER, " w v<C-u>value 1.2<CR>", a => assert!((tuimoledit::edit::measure(a.frame(), &a.selection).unwrap() - 1.2).abs() < 1e-6);
    value_unchosen: WATER, "v", a => assert!(a.error && a.prompt.is_none());
    add_h_count: "1\n\nFe 0 0 0\n", "3a", a => atoms(a, 4);
    add_h_capped: "1\n\nFe 0 0 0\n", "999a", a => atoms(a, 13);
    fill_key: "1\n\nC 0 0 0\n", "A", a => atoms(a, 5);
    delete_key: WATER, " w <Del>", a => atoms(a, 1);
    replace_prompt: WATER, "Grme<CR>", a => atoms(a, 6);
    draw_tool_places: "", "i<CR>", a => atoms(a, 5);
    draw_palette: "", "gpO<CR><CR>", a => atoms(a, 3);
    esc_leaves_draw: WATER, "i<Esc>", a => assert!(!a.draw);
    style_cycles: WATER, "sss", a => assert_eq!(a.look, tuimoledit::view::Look::BallStick);
    labels_cycle: WATER, "glglglgl", a => assert_eq!(a.labels, tuimoledit::view::Labels::ElementNumber);
    zoom_keys: WATER, "99999+", a => assert_eq!(a.camera.zoom, 200.0);
    zoom_out_keys: WATER, "99999-", a => assert_eq!(a.camera.zoom, 0.05);
    pan_and_reset: WATER, "HJKL3H0", a => assert!(a.needs_fit);
    rotate_arrows: WATER, "hjklzZ<Left><Right><Up><Down>99999h", a => atoms(a, 3);
    frames_step: "1\n\nH 0 0 0\n1\n\nH 0 0 1\n1\n\nH 0 0 2\n", ">>", a => assert_eq!(a.current, 2);
    frames_wrap: "1\n\nH 0 0 0\n1\n\nH 0 0 1\n1\n\nH 0 0 2\n", "<lt>", a => assert_eq!(a.current, 2);
    frames_count: "1\n\nH 0 0 0\n1\n\nH 0 0 1\n1\n\nH 0 0 2\n", "100>", a => assert_eq!(a.current, 1);
    play_needs_frames: WATER, "P", a => assert!(!a.playing);
    bounce_toggle: WATER, "B", a => assert!(a.bounce);
    q_quits: WATER, "q", a => assert!(a.quit);
    q_dirty_warns: WATER, "xq", a => assert!(!a.quit && a.error);
    qq_drops: WATER, "xqq", a => assert!(a.quit);
    q_then_other_key_disarms: WATER, "xqwq", a => assert!(!a.quit);
    ctrl_c_twice: WATER, "x<C-c><C-c>", a => assert!(a.quit);
    f1_help_and_close: WATER, "<F1>jjkG<PageUp><PageDown>g<Esc>", a => assert!(a.help.is_none());
    colon_count_makes_range: ETHANE, "3:d<CR>", a => atoms(a, 5);
    colon_one_count: ETHANE, "1:d<CR>", a => atoms(a, 7);
    colon_count_on_empty: "", "5:", a => assert_eq!(a.prompt.as_deref(), Some(".,.+0"));
    prompt_backspace_closes: WATER, ":<BS>", a => assert!(a.prompt.is_none());
    prompt_edit: WATER, ":goto 2<BS>3<CR>", a => at(a, 2);
    prompt_clear: WATER, ":junk<C-u>goto 2<CR>", a => at(a, 1);
    prompt_delete_word: WATER, ":goto 2<C-w>3<CR>", a => at(a, 2);
    prompt_ctrl_c: WATER, ":d<C-c>", a => { atoms(a, 3); assert!(a.prompt.is_none()); };
    history_up: WATER, ":goto 2<CR>gg:<Up><CR>", a => at(a, 1);
    history_up_down: WATER, ":goto 2<CR>:goto 3<CR>gg:<Up><Up><Down><CR>", a => at(a, 2);
    history_up_empty: WATER, ":<Up><Down>", a => assert_eq!(a.prompt.as_deref(), Some(""));
    search_history_apart: ETHANE, ":goto 1<CR>/C2<CR>/<Up>", a => assert_eq!(a.prompt.as_deref(), Some("C2"));
    tab_completes_command: WATER, ":superc<Tab>", a => assert_eq!(a.prompt.as_deref(), Some("supercell "));
    tab_cycles: WATER, ":fi<Tab><Tab>", a => assert!(a.prompt.as_deref().unwrap().starts_with("fi"));
    tab_backwards: WATER, ":fi<STab>", a => assert!(a.prompt.as_deref().unwrap().starts_with("fit"));
    tab_setting: WATER, ":set noa<Tab>", a => assert_eq!(a.prompt.as_deref(), Some("set noaxes "));
    tab_geometry: WATER, ":ligand geom=oc<Tab>", a => assert_eq!(a.prompt.as_deref(), Some("ligand geom=octahedral "));
    tab_after_range: WATER, ":%fil<Tab>h<CR>", a => atoms(a, 3);
    tab_nothing: WATER, ":zzz<Tab>", a => assert_eq!(a.prompt.as_deref(), Some("zzz"));
    tab_in_search_does_nothing: WATER, "/H<Tab>", a => assert_eq!(a.prompt.as_deref(), Some("H"));
    tab_file_missing_directory: WATER, ":open /nonexistent/<Tab>", a => assert_eq!(a.prompt.as_deref(), Some("open /nonexistent/"));
    wide_characters_in_prompt: WATER, ":open 水素.xyz<BS>", a => assert_eq!(a.prompt.as_deref(), Some("open 水素.xy"));
    keys_on_empty: "", "wbxddyyp.ujk ][{}mvera AGgg$^()n*<Tab><CR><Del><Esc>5x3Gdimdis", a => atoms(a, 0);
    keys_on_one_atom: "1\n\nH 0 0 0\n", "wb()Gggxup", a => assert!(a.natoms() <= 2);
    ligand_keys: COMPLEX, " w :ligand <CR>", a => atoms(a, 6);
}
