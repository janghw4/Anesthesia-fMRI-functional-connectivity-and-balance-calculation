function C=clustering_coef_bu_fast(G)
    n = size(G,1);

    % binary, symmetric, zero diagonal
    G = G~=0;
    G(1:n+1:end) = 0;
    G = G | G.';              % ensure symmetry

    % convert to sparse if reasonably sparse
    if ~issparse(G) && nnz(G) < 0.25*n*n
        G = sparse(G);
    end

    k   = full(sum(G,2));     % degree vector (n x 1)

    % 2 * triangles per node = row-sum of (A^2 .* A)
    A2  = G*G;                                % sparse* sparse
    twotri = full(sum(A2 .* G, 2));           % n x 1

    den = k .* (k - 1);                       % n x 1
    C   = zeros(n,1);
    mask = den > 0;
    C(mask) = twotri(mask) ./ den(mask);      % equals (2*E)/(k*(k-1))
end