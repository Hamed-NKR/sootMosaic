function x = lsq_admit(a, b, first, retry, measure)
% "lsq_admit" runs a nonnegative solve, its retry and the acceptance tests.
% ----------------------------------------------------------------------- %
%
% Inputs:
%     a, b: Weighted matrix and column data of the nonnegative solve
%     first: Handle returning the first candidate of the requested solver
%     retry: Handle returning the active-set candidate tried after a first...
%         ...refusal
%     measure: Handle returning the relative gradient measure of a candidate
% Outputs:
%     x: The admitted candidate. sootMosaic:LSQ:Optimality is raised when...
%         ...the retry fails the relative gradient test and lsq_kkt
% ----------------------------------------------------------------------- %
% Method: The relative gradient test at 1e-8 decides first and the...
%     ...columnwise KKT test of lsq_kkt only where it refuses (Boyd and...
%     ...Vandenberghe 2004, Sec. 5.5.3; Higham 2002, Lemma 3.1).
% Part of INV.LSQ, adapted from +invert/lsq.m under GPL-3 (see LSQ.m).
% Modified 26 Nov 2026: solve, retry and acceptance sequence of INV.LSQ...
%     ...in a file of its own, with the columnwise KKT test added.

x = first();
if measure(x) > 1e-8
    x = retry();
end
if measure(x) > 1e-8 && ~lsq_kkt(a, b, x)
    error('sootMosaic:LSQ:Optimality', ...
        'Nonnegative solve failed.');
end
end
