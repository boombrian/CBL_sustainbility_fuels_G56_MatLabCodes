function save_fig_OME12_5(fh, d, name)
exportgraphics(fh, fullfile(d,[name '.pdf']), 'ContentType','vector');
exportgraphics(fh, fullfile(d,[name '.png']), 'Resolution',300);
end
