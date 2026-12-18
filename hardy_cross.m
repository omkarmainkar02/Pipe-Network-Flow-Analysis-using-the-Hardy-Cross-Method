%% Hardy Cross method - flow distribution in a pipe network
% Test case: Example 6.7 (Fig. 6.21)
% Head loss in a pipe: h = R*Q*|Q|^(n-1), with n = 2
%
% Loops are listed clockwise. A pipe's flow counts as positive in a loop
% if it runs clockwise, and the signs are worked out from the pipe
% directions below.

clear; clc; close all;

%% 1. Input data
% Nodes: a = 1, b = 2, c = 3, d = 4
nodeNames = {'a','b','c','d'};

% Each row is [from  to  R]. Q0 is the guessed flow in the from -> to direction.
%   ab: a->b  R=4  Q0=40
%   ad: a->d  R=5  Q0=20
%   bd: b->d  R=8  Q0=15
%   bc: b->c  R=5  Q0=25
%   dc: d->c  R=6  Q0=15
pipes = [1 2 4;
         1 4 5;
         2 4 8;
         2 3 5;
         4 3 6];
Q0 = [40; 20; 15; 25; 15];

% Flow entering (+) or leaving (-) the network at each node
extFlow = [60; 0; -40; -20];

% Each loop is a list of nodes in clockwise order
loops = { [1 2 4], ...   % loop 1: a -> b -> d -> a
          [2 3 4] };     % loop 2: b -> c -> d -> b

n       = 2;       % exponent in h = R*Q^n
tol     = 1e-6;    % stop when the corrections get smaller than this
maxIter = 100;

%% 2. Setup
R  = pipes(:,3);
np = size(pipes,1);
nl = numel(loops);

% The starting guess has to satisfy continuity, so check it first
checkKCL(pipes, Q0, extFlow, nodeNames, 'Initial guess');

% Sign matrix S, one row per loop and one column per pipe:
%   +1 if the pipe runs the same way as the loop (clockwise)
%   -1 if it runs against it
%    0 if the pipe isn't part of the loop
S = zeros(nl, np);
for k = 1:nl
    ln = loops{k};
    for j = 1:numel(ln)
        u = ln(j);
        v = ln(mod(j, numel(ln)) + 1);
        idx = find(pipes(:,1)==u & pipes(:,2)==v);       % pipe runs u -> v
        if ~isempty(idx)
            S(k, idx) = +1;
        else
            idx = find(pipes(:,1)==v & pipes(:,2)==u);   % pipe runs v -> u
            if isempty(idx)
                error('Loop %d: no pipe between nodes %s and %s', ...
                      k, nodeNames{u}, nodeNames{v});
            end
            S(k, idx) = -1;
        end
    end
end

%% 3. Hardy Cross iterations
Q = Q0;
hist = zeros(maxIter, np);       % flows after each iteration
dQhist = zeros(maxIter, nl);     % corrections after each iteration
converged = false;

fprintf('\n%-5s', 'Iter');
for k = 1:nl, fprintf('%-12s', sprintf('dQ_loop%d', k)); end
fprintf('\n');

for it = 1:maxIter
    dQ_it = zeros(1, nl);
    for k = 1:nl
        % Loops are done one after another, so loop 2 already sees the
        % flows that loop 1 just changed
        s   = S(k,:)';
        num = sum(s .* R .* Q .* abs(Q).^(n-1));        % total head loss around the loop
        den = sum(n * R .* abs(Q).^(n-1) .* (s~=0));    % rate of change of that head loss
        dQ  = -num / den;
        Q   = Q + s * dQ;                               % same correction on every pipe in the loop
        dQ_it(k) = dQ;
    end
    hist(it,:)   = Q';
    dQhist(it,:) = dQ_it;

    fprintf('%-5d', it);
    fprintf('%-12.6f', dQ_it);
    fprintf('\n');

    if max(abs(dQ_it)) < tol
        converged = true;
        break;
    end
end
hist   = hist(1:it,:);
dQhist = dQhist(1:it,:);

%% 4. Results
if converged
    fprintf('\nConverged in %d iterations (tol = %g)\n', it, tol);
else
    fprintf('\nDid not converge in %d iterations\n', maxIter);
end

pipeNames = cell(np,1);
for i = 1:np
    pipeNames{i} = [nodeNames{pipes(i,1)} nodeNames{pipes(i,2)}];
end

% A negative Q means the water actually flows against the assumed direction
fprintf('\n%-6s %-6s %-12s %-12s\n', 'Pipe', 'R', 'Q_final', 'Direction');
for i = 1:np
    if Q(i) >= 0
        dirStr = [nodeNames{pipes(i,1)} ' -> ' nodeNames{pipes(i,2)}];
    else
        dirStr = [nodeNames{pipes(i,2)} ' -> ' nodeNames{pipes(i,1)}];
    end
    fprintf('%-6s %-6g %-12.4f %s\n', pipeNames{i}, R(i), abs(Q(i)), dirStr);
end

checkKCL(pipes, Q, extFlow, nodeNames, 'Final solution');

% Head loss around each loop should now be close to zero
for k = 1:nl
    hl = sum(S(k,:)' .* R .* Q .* abs(Q).^(n-1));
    fprintf('Loop %d: sum of head losses = %.3e\n', k, hl);
end

%% 5. Comparison with the book
% Final flows from Example 6.7 - check these against the book's table
Qref = [30.619; 29.381; 8.412; 22.207; 17.793];  % ab ad bd bc dc
err  = abs(Q - Qref);
fprintf('\nMax deviation from book values = %.4f\n', max(err));
if max(err) < 0.01
    disp('Matches the book solution.');
else
    disp('Does not match the book - check the inputs.');
end

%% 6. Plots
% Figure 1: how the flows and the corrections change with each iteration
figure('Name','Convergence');
subplot(1,2,1);
plot(0:it, [Q0'; hist], '-o', 'LineWidth', 1.4);
xlabel('Iteration'); ylabel('Discharge Q'); grid on;
legend(pipeNames, 'Location', 'best'); title('Pipe discharge vs iteration');

subplot(1,2,2);
semilogy(1:it, abs(dQhist) + eps, '-s', 'LineWidth', 1.4);   % eps avoids log(0)
xlabel('Iteration'); ylabel('|\DeltaQ|'); grid on;
legend(arrayfun(@(k) sprintf('Loop %d',k), 1:nl, 'UniformOutput', false));
title('Loop correction (log scale)');

% Figure 2: the network with the final flow in each pipe
xy = [0 1; 1 1; 1 0; 0 0];   % where a, b, c, d sit on the plot
figure('Name','Network'); hold on; axis equal off;
for i = 1:np
    u = pipes(i,1); v = pipes(i,2);
    if Q(i) < 0, tmp = u; u = v; v = tmp; end    % flip the arrow if the flow is reversed
    p1 = xy(u,:); p2 = xy(v,:);
    quiver(p1(1), p1(2), p2(1)-p1(1), p2(2)-p1(2), 0.85, ...
           'LineWidth', 2, 'MaxHeadSize', 0.4);
    mid = (p1+p2)/2;
    text(mid(1), mid(2)+0.05, sprintf('%s: %.2f', pipeNames{i}, abs(Q(i))), ...
         'HorizontalAlignment','center','FontWeight','bold','BackgroundColor','w');
end
for j = 1:4
    plot(xy(j,1), xy(j,2), 'ko', 'MarkerFaceColor','y', 'MarkerSize', 12);
    text(xy(j,1)-0.06, xy(j,2)+0.06, nodeNames{j}, 'FontSize', 14);
end
title('Final pipe discharges');

%% Local function
function checkKCL(pipes, Q, extFlow, nodeNames, label)
% Prints inflow minus outflow at every node (should be zero)
    nn = numel(extFlow);
    net = extFlow(:);
    for i = 1:size(pipes,1)
        net(pipes(i,1)) = net(pipes(i,1)) - Q(i);   % flow leaves the 'from' node
        net(pipes(i,2)) = net(pipes(i,2)) + Q(i);   % flow reaches the 'to' node
    end
    fprintf('\nKCL check (%s):\n', label);
    for j = 1:nn
        fprintf('  node %s: imbalance = %.3e\n', nodeNames{j}, net(j));
    end
    if max(abs(net)) > 1e-6
        warning('Continuity violated in "%s"', label);
    end
end
