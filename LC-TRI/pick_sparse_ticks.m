function idx = pick_sparse_ticks(N, max_show)

    if N <= max_show
        idx = 1:N;
    else
        idx = unique(round(linspace(1, N, max_show)));
    end

    if idx(1) ~= 1
        idx = [1 idx];
    end
    if idx(end) ~= N
        idx = [idx N];
    end

    idx = unique(idx);
end