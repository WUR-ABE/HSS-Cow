function [y, x, u] = DefineSignals(ops, input)

y = zeros(ops.ny, ops.N);                          % measurement
x = zeros(ops.nx, ops.N+1);                        % state
% Average cow initial state (can be different depends on the gentics of the cow)
x(:, 2) = [42.6969; 0; 1.3281; 12.2168; 0.4594; 0; 0; 0; 0; 0.5406; 0];

u = repmat(input, 1, ops.N);                       % control signal

end
