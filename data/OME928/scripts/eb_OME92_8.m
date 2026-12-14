function h = eb_OME92_8(ax, x, y, e, c, mk)
%EB_OME92_8 Line + markers sorted by x, with vertical error bars when e is given (e = [] -> no error bars).
x = x(:); y = y(:); [x,o] = sort(x); y = y(o);
ok = ~isnan(x) & ~isnan(y);
if isempty(e)
    h = plot(ax, x(ok), y(ok), ['-' mk], 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 6);
else
    e = e(:); e = e(o);
    h = errorbar(ax, x(ok), y(ok), e(ok), ['-' mk], 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 6, 'CapSize', 4);
end
end
