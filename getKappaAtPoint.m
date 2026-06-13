function kappa = getKappaAtPoint(point, k1perm, domain_box)
% Evalúa k(x) en un punto usando nearest neighbor sobre la grilla k1perm

    if nargin < 3 || isempty(domain_box)
        xmin=0; xmax=1; ymin=0; ymax=1;
    else
        xmin = domain_box(1); xmax = domain_box(2);
        ymin = domain_box(3); ymax = domain_box(4);
    end

    sz = size(k1perm);

    x_norm = max(0, min(1, (point(1)-xmin)/(xmax-xmin) ));
    y_norm = max(0, min(1, (point(2)-ymin)/(ymax-ymin) ));

    % Nearest neighbor correcto
    ix = round(x_norm * (sz(2)-1)) + 1;
    iy = round(y_norm * (sz(1)-1)) + 1;

    kappa = k1perm(iy, ix);
end