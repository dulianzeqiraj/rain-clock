function rc_make_figures()
%RC_MAKE_FIGURES  All figures of the paper.
%   RC_MAKE_FIGURES draws Figs. 1 to 11 from the stored results.

    rc_fig_scheme();
    rc_fig_clock();
    rc_fig_plume();
    rc_fig_step();
    rc_fig_storage();
    rc_fig_bands();
    rc_fig_mixed();
    rc_fig_model();
    rc_fig_rain();
    rc_fig_maps();
    rc_fig_wells();
end
