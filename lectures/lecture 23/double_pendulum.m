% Double pendulum with explicit length constraints
%   c_1(q) = 0.5*q1'*q1 - l_1^2
%   c_2(q) = 0.5*(q2-q1)'*(q2-q1) - l_2^2
% State x = [q1; q2; v1; v2], where q1, q2 are the 2D positions of the masses.

m1 = 1.0;  m2 = 1.0;
l1 = 1.0;  l2 = 1.0;
g  = 9.8;

theta1 = 120*pi/180;   % angle of link 1 from vertical
theta2 = 0*pi/180;   % angle of link 2 from vertical

q1_0 = l1*[sin(theta1); -cos(theta1)];
q2_0 = q1_0 + l2*[sin(theta2); -cos(theta2)];
v0   = zeros(4,1);

x0 = [q1_0; q2_0; v0];

opts = odeset('RelTol',1e-8,'AbsTol',1e-8);
[tsoln,xsoln] = ode45(@dynamics, [0:0.05:20], x0, opts);

q1 = xsoln(:,1:2);
q2 = xsoln(:,3:4);

figure(1);
plot(tsoln, q1(:,1), tsoln, q2(:,1));
xlabel('t'); ylabel('x'); legend('mass 1','mass 2');

figure(2);
plot(q1(:,1), q1(:,2), q2(:,1), q2(:,2));
axis equal; xlabel('x'); ylabel('y'); legend('mass 1','mass 2');

% Constraint drift (link lengths should stay at their initial values)
len1 = sqrt(sum(q1.^2,2));
len2 = sqrt(sum((q2-q1).^2,2));
figure(3);
plot(tsoln, len1 - len1(1), tsoln, len2 - len2(1));
xlabel('t'); ylabel('length error'); legend('link 1','link 2');

animate_double_pendulum(tsoln, xsoln)

function xdot = dynamics(t,x)
    m1 = 1.0;  m2 = 1.0;
    g  = 9.8;

    M = blkdiag(m1*eye(2), m2*eye(2));

    q1 = x(1:2);  q2 = x(3:4);
    v1 = x(5:6);  v2 = x(7:8);
    v  = x(5:8);

    % Constraint Jacobian J = dc/dq (2x4)
    J = [ q1',          zeros(1,2);
         (q1-q2)',     (q2-q1)'  ];

    % Gravity (as in the single pendulum: M*vdot + b + J'*lambda = 0)
    b = [0; m1*g; 0; m2*g];

    % Jdot*v terms from differentiating J*v = 0
    d = [ v1'*v1;
          (v2-v1)'*(v2-v1) ];

    z = [M J'; J zeros(2)] \ [-b; -d];

    vdot   = z(1:4);
    lambda = z(5:6);

    xdot = [v; vdot];
end
