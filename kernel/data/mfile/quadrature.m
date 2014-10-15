function y = quadrature(N)
%  Generation des tables de quadrature.
[q1,w1] = simplexquad(1,1);
[q2,w2] = simplexquad(1,2);
[q3,w3] = simplexquad(1,3);

t1 = [1,1];
t2 = [1,1];
t3 = [1,1];

y = 0;

for i = 2:N
   [q,w] = simplexquad(i,1);
   q1 = [q1;q];
   w1 = [w1;w];
   j = 2*i-2;
   t1(j,1) = t1(j-1,2) + 1;
   t1(j,2) = length(w1);
   t1(j+1,1) = t1(j,1);
   t1(j+1,2) = t1(j,2);
   
   [q,w] = simplexquad(i,2);
   q2 = [q2;q];
   w2 = [w2;w];
   j = 2*i-2;
   t2(j,1) = t2(j-1,2) + 1;
   t2(j,2) = length(w2);
   t2(j+1,1) = t2(j,1);
   t2(j+1,2) = t2(j,2);
   
   [q,w] = simplexquad(i,3);
   q3 = [q3;q];
   w3 = [w3;w];
   j = 2*i-2;
   t3(j,1) = t3(j-1,2) + 1;
   t3(j,2) = length(w3);
   t3(j+1,1) = t3(j,1);
   t3(j+1,2) = t3(j,2);
end

%  Ecriture des tables de quadratures 
%  1D
fid = fopen('Quadrature1D.dat','w');
m = 2*N-1;
fprintf(fid,'%i\n',m);
for i = 1:m
   fprintf(fid,'%i %i\n', t1(i,1), t1(i,2));
end

m = length(w1);
for i = 1:m
   fprintf(fid,'%20.14e %20.14e\n',q1(i),w1(i));
end
fclose(fid);

%  2D
fid = fopen('Quadrature2D.dat','w');
m = 2*N-1;
fprintf(fid,'%i\n',m);
for i = 1:m
   fprintf(fid,'%i %i\n', t2(i,1), t2(i,2));
end

m = length(w2);
for i = 1:m
   fprintf(fid,'%20.14e %20.14e %20.14e\n',q2(i,1),q2(i,2),w2(i));
end
fclose(fid);

%  3D
fid = fopen('Quadrature3D.dat','w');
m = 2*N-1;
fprintf(fid,'%i\n',m);
for i = 1:m
   fprintf(fid,'%i %i\n', t3(i,1), t3(i,2));
end

m = length(w3);
for i = 1:m
   fprintf(fid,'%20.14e %20.14e %20.14e %20.14e\n',q3(i,1),q3(i,2),q3(i,3),w3(i));
end
fclose(fid);