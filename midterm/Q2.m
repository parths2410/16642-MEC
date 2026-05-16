A = [-10, -0.1,    0; 
       0,    0,    1;
       0,   -1,  -0.1 ];

T = [0, 1, 3; 
     2, 4, 6;
     5, 7, 0];

TAT1 = T * A * inv(T);

eigA = eig(A);

eigTAT1 = eig(TAT1);