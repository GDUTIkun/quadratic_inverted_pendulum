function [A, B] = equation()
    syms t x(t) q1(t) q2(t)
    global m0 m1 m2 h L1 L2 g
    
    %=========解开注释可以看化简后公式========%

    l1 = 1/2*L1;
    l2 = 1/2*L2;
    J1 = 1/3*m1*L1^2;
    J2 = 1/3*m2*L2^2;
    
    q = [x(t); q1(t); q2(t)];
    dq = diff(q, t);
    
    T0 = 1/2*m0*dq(1)^2;
    
    x1 = q(1)-l1*sin(q(2));
    y1 = h+l1*cos(q(2));
    vx1 = diff(x1, t);
    vy1 = diff(y1, t);
    T1 = 1/2*m1*(vx1^2+vy1^2) + 1/2*J1*dq(2)^2;
    V1 = m1*g*y1;
    % T1_collected = collect(T1, dq(1)*dq(2));
    % T1_collected = collect(T1_collected, dq(2)^2);
    % T1_collected = collect(T1_collected, dq(1)^2);
    
    x2 = q(1)-l2*sin(q(3))-L1*sin(q(2));
    y2 = h+l2*cos(q(3))+L1*cos(q(2));
    vx2 = diff(x2, t);
    vy2 = diff(y2, t);
    T2 = expand(1/2*m2*(vx2^2+vy2^2) + 1/2*J2*dq(3)^2);
    V2 = m2*g*y2;
    % T2_collected = collect(T2, dq(1)*dq(3));
    % T2_collected = collect(T2_collected, dq(2)*dq(3));
    % T2_collected = collect(T2_collected, dq(1)*dq(2));
    % T2_collected = collect(T2_collected, dq(3)^2);
    % T2_collected = collect(T2_collected, dq(2)^2);
    % T2_collected = collect(T2_collected, dq(1)^2);
    
    V = V1+V2;
    % V_collected = collect(V, l1);
    % V_collected = collect(V_collected, l2);
    
    T = expand(T0+T1+T2);
    T_collected = collect(T, dq(1)*dq(3));
    T_collected = collect(T_collected, dq(2)*dq(3));
    T_collected = collect(T_collected, dq(1)*dq(2));
    T_collected = collect(T_collected, dq(3)^2);
    T_collected = collect(T_collected, dq(2)^2);
    T_collected = collect(T_collected, dq(1)^2);
    T_simplified = simplify(T_collected);
    % pretty(T_simplified)
    

    % 拉格朗日得出的系统方程：M*ddq + C*dq + G*q = F;
    M_matrix = hessian(T_simplified, dq);
    M_matrix = simplify(M_matrix);
    % pretty(M_matrix);
    
    
    num_coords = 3;
    C_matrix = sym(zeros(3));
    
    for i=1:num_coords
        for j =1:num_coords
            temp_sum = sym(0);
            for k = 1:num_coords
                M_ij_k = diff(M_matrix(i,j), q(k));
                M_ik_j = diff(M_matrix(i,k), q(j));
                M_jk_i = diff(M_matrix(j,k), q(i));
                
                christoffel = 1/2 * (M_ik_j + M_ij_k - M_jk_i);
                
                temp_sum = temp_sum + christoffel * dq(k);
            end
            C_matrix(i,j) = temp_sum;
        end
    end 
    
    
    C_matrix;
    G_vector = jacobian(V, q).';
    
    %线性化
    q_eq = [0; 0; 0];
    dq_eq = [0; 0; 0];
    
    M_lin = subs(M_matrix, q, q_eq);
    C_lin = subs(C_matrix, [q; dq], [q_eq; dq_eq]);
    G_lin = jacobian(G_vector, q);
    G_lin = subs(G_lin, q, q_eq);
    
    H = [1;0;0];
    
    A = [zeros(3) eye(3)
         -inv(M_lin)*G_lin zeros(3)];
    B = [zeros(3,1);inv(M_lin)*H];
    A = double(A);
    B = double(B);

end