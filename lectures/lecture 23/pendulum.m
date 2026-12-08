m = 1.0;
l = 1.0;
g = 9.8;

M = m*eye(2);

theta0 = 30*pi/180;

q0 = l*[sin(theta0); -cos(theta0)];
v0 = [0; 0];

x0 = [q0; v0];

%opts = odeset('RelTol',1e-8,'AbsTol',1e-8);
[tsoln,xsoln] = ode45(@dynamics, [0:0.05:60], x0);

figure(1);
plot(tsoln,xsoln(:,1));
figure(2);
plot(xsoln(:,1),xsoln(:,2));

animate_pendulum(tsoln, xsoln);

function xdot = dynamics(t,x)
    m = 1.0;
    l = 1.0;
    g = 9.8;

    M = m*eye(2);

    q = x(1:2);
    v = x(3:4);

    J = q';
    b = [0; m*g];
    d = v'*v;

    z = [M J'; J 0]\[-b; -d];

    vdot = z(1:2);
    lambda = z(3);

    xdot = [v; vdot];
end