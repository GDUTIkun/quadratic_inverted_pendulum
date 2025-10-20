clear;
clc;

global m0 m1 m2 L1 L2 g h
m0 = 3;
m1 = 0.1;
m2 = 0.2;
L1 = 0.1;
L2 = 0.2;
g = 9.81;
h = 0.05;

wheel_damping = 1e-5;
joint_damping = 1e-5;

global  k


x0 = 0;
y0 = 0.12;
q1_0 = 0;
q2_0 = 15;


LQR = 1;

if LQR
    k =invpenLQR()
end
