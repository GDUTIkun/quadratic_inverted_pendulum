function k = invapenLQR()
global m m1 m2 L1 L2 g;

[A, B] = equation();

C = eye(6);
D = 0;

sys = ss(A,B,C,D)
sys_d  = c2d(sys,0.01);

Q = diag([20,100,300,20,100,100]);
R = 1;

k = dlqr(sys_d.A,sys_d.B,Q,R);

%可控性判断
%co = ctrb(sys_d.A, sys_d.B);
%rank(co);

%稳定性判断
% T = sys_d.A-sys_d.B*k;
% eig(T)

end
