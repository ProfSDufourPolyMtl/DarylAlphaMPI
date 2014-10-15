function ndiff = testQuad(N,dim)
[x,w] = simplexquad(N,dim);
p     = polynome(2*N-1,dim);

n = size(p,1)
m = length(w)
diff = zeros(n,1);

if(dim==1)
   for i = 1:n
      for k = 1:m
         diff(i) = diff(i) + w(k)*x(k,1)^p(i,1);
      end
      diff(i) = abs(diff(i) - intLine(p(i,1)))/intLine(p(i,1));
   end
elseif(dim==2)
   for i = 1:n
      for k = 1:m
         diff(i) = diff(i) + w(k)*x(k,1)^p(i,1)*x(k,2)^p(i,2);
      end
      diff(i) = abs(diff(i) - intTria(p(i,1),p(i,2)))/intTria(p(i,1),p(i,2));
   end
else
   for i = 1:n
      for k = 1:m
         diff(i) = diff(i) + w(k)*x(k,1)^p(i,1)*x(k,2)^p(i,2)*x(k,3)^p(i,3);
      end
      diff(i) = abs(diff(i) - intTetra(p(i,1),p(i,2),p(i,3)))/intTetra(p(i,1),p(i,2),p(i,3));
   end
end

ndiff = norm(diff,'inf');