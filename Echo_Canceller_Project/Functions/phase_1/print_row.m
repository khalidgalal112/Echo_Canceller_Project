function print_row(name, x)
    x = x(:)';
    fprintf('%s = [', name);
    fprintf('%.4g,', x(1:end-1));
    fprintf('%.4g]\n', x(end));
end