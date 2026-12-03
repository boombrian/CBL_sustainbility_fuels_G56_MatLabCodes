function SOI = detect_soi(Ca, I)

iW  = find(Ca >= -60 & Ca <= 30);
nC  = size(I, 2);
SOI = nan(1, nC);
for j = 1:nC
    Iw   = I(iW, j);
    base = median(I(:, j));                 % injector is off most of the cycle
    if max(Iw) - base < 0.1                
        continue
    end
    k = find(Iw > base + 0.5*(max(Iw) - base), 1);
    SOI(j) = Ca(iW(k));
end
end
