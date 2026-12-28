function rc_fig_save(f, name)
%RC_FIG_SAVE  Write a figure to the folder figures.
%   RC_FIG_SAVE(F, NAME) writes NAME.png (600 dpi) and NAME.pdf (vector) and closes the
%   figure F.

    P = rc_paths();
    rc_shrink(f, 0.96);
    exportgraphics(f, fullfile(P.fig, [name '.png']), 'Resolution', 600);
    exportgraphics(f, fullfile(P.fig, [name '.pdf']), 'ContentType', 'vector');
    close(f);
    fprintf('%s written\n', name);
end
