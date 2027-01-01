clear;
syms s d;
a = [0 0 -s/2-d/12 2*s+4*d/3 -3*s/2-5*d/2 4*d/3 -d/12 0 0];
A = zeros(2,9);
for i = -2:2
    A = vertcat(A,circshift(a,i));
end
A = vertcat(A,zeros(2,9));
RHS = simplify(eye(9) + A + 0.5*A*A);
