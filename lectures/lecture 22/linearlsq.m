m = 1.0;
k = 1.0;
c = 0.1;

A = [0 1;
     -k/m -c/m];

h = 0.05;
Nt = 500;
Ad = expm(h*A);

xtraj = zeros(2,Nt);
xtraj(:,1) = randn(2,1);
for k = 1:(Nt-1)
    xtraj(:,k+1) = Ad*xtraj(:,k) + 0.1*randn(2,1);
end

plot(xtraj(1,:))

y = vec(xtraj(:,2:end));

H = kron(xtraj(:,1:(Nt-1))',eye(2));

z = (H'*H)\H'*y;

Adest = reshape(z,2,2);

Aest = log(Aest1)/h;

xtraj2 = zeros(2,Nt);
xtraj2(:,1) = xtraj(:,1);
for k = 1:(Nt-1)
    xtraj2(:,k+1) = Adest*xtraj2(:,k);
end

hold on
plot(xtraj2(1,:))

A2 = blkdiag(A,A);

xtraj