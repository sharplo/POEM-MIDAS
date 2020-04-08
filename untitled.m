rng(123)
A = [3 2 4; 2 -3 1; 1 1 2];
A_inv = inv(A);

rx = 0.5;
rt = 0.85;
row = [1 rx rt rx*rt rx*rx rt*rt];
B = [ones([1,6]);row;power(row,2);power(row,3);power(row,4);power(row,5)];
B_inv = inv(B)