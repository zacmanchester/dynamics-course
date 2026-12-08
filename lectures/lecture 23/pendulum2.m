m = 1.0;
l = 1.0;
g = 9.8;

M = m*eye(2);

theta0 = 30*pi/180;

q0 = l*[sin(theta0); -cos(theta0)];
v0 = [0; 0];

x0 = [q0; v0];
h = 0.01;
N = round(60/h);
xtraj = zeros(4,N+1);
xtraj(:,1) = x0;
for k = 1:N
    xtraj(:,k+1) = step(h,xtraj(:,k));
end
t = h*(0:N);

figure(1);
plot(t, xtraj(1,:));
xlabel('t'); ylabel('x');

figure(2);
plot(t, sqrt(sum(xtraj(1:2,:).^2,1)) - l);
xlabel('t'); ylabel('length error');

animate_pendulum(t', xtraj');


function xn = step(h,x)
    m = 1.0;
    l = 1.0;
    g = 9.8;

    M = m*eye(2);

    qk = x(1:2);
    vk = x(3:4);

    b = [0; m*g];

    vn = vk;
    qn = qk + h*vn;
    Jk = qk';
    for iter = 1:5
        J = qn';
        c = 0.5*(qn'*qn) - 0.5*l*l;

        z = [M Jk'; J 0]\[-h*b - M*(vn-vk); -c/h];

        vn = vn + z(1:2);
        qn = qk + h*vn;
    end
    %lambda = z(3)/h;

    xn = [qn; vn];
end
