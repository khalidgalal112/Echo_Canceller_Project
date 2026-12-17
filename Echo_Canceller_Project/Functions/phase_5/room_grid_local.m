function hc = room_grid_local(tau,a,Fa)
    hc = accumarray(round(tau(:)*Fa)+1,a(:));
end