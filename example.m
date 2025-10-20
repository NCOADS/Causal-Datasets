% Example of using causality_est.m.
% Shown here is the 1st case in Table 1.
% The accurate result should be T21=0.11, T12=0.

x = load('PRE2014.dat');	% remove the remarks in the file first.

range = 5000:100000;
t = x(range,1);
x1 = x(range, 2);
x2 = x(range, 3);

dt = t(2) - t(1);

[T21, err90_21, err95_21, err99_21] = causality_est(x1, x2, 1);
[T12, err90_12, err95_12, err99_12] = causality_est(x2, x1, 1);

T21 = T21/dt;
T12 = T12/dt;


[tau21, dH1_star, dH1_noise] = tau_est(x1, x2, 1);
[tau12, dH2_star, dH2_noise] = tau_est(x2, x1, 1);

