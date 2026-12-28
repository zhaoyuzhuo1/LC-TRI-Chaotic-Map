%% ---------------- 函数定义 ----------------
function [transient_len,cycle_len] = get_transient_and_cycle(x0,f_map,m)
% 与论文一致：从 x0 出发，找到暂态长度和周期长度
    visited = zeros(1,m);
    x = x0; transient_len = 0;
    while visited(x+1)==0
        visited(x+1) = transient_len + 1;
        x = f_map(x);
        transient_len = transient_len + 1;
        if transient_len > m
            transient_len = m; cycle_len = 0; return;
        end
    end
    cycle_start = visited(x+1);
    cycle_len = transient_len - cycle_start + 1;
    transient_len = cycle_start - 1;
end
