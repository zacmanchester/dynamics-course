m = 1.0;
k = 1.0;
c = 0.1;

A = [0 1;
     -k/m -c/m];

h = 0.05;
Nt = 500;
Ad = expm(h*blkdiag(A,A));

xtraj = zeros(4,Nt);
xtraj(:,1) = [0;0; randn(2,1)];
for k = 1:(Nt-1)
    xtraj(:,k+1) = Ad*xtraj(:,k); %+ 0.1*randn(4,1);
end

plot(xtraj(1,:))
hold on
plot(xtraj(3,:))

y = vec(xtraj(:,2:end));

H = kron(xtraj(:,1:(Nt-1))',eye(2));

z = (H'*H)\H'*y;

Adest = reshape(z,2,2);

Aest = log(Aest1)/h;
