m1 = 1.0;  m2 = 1.0;
l1 = 1.0;  l2 = 1.0;
g  = 9.8;

theta1 = 120*pi/180;
theta2 = 0*pi/180;

q1_0 = l1*[sin(theta1); -cos(theta1)];
q2_0 = q1_0 + l2*[sin(theta2); -cos(theta2)];

x0 = [q1_0; q2_0; zeros(4,1)];
h = 0.01;
N = round(60/h);
xtraj = zeros(8,N+1);
xtraj(:,1) = x0;
for k = 1:N
    xtraj(:,k+1) = step(h,xtraj(:,k));
end
t = h*(0:N);

q1 = xtraj(1:2,:);
q2 = xtraj(3:4,:);

figure(1);
plot(t, q1(1,:), t, q2(1,:));
xlabel('t'); ylabel('x'); legend('mass 1','mass 2');

figure(2);
plot(t, sqrt(sum(q1.^2,1)) - l1, t, sqrt(sum((q2-q1).^2,1)) - l2);
xlabel('t'); ylabel('length error'); legend('link 1','link 2');

animate_double_pendulum(t', xtraj');

function xn = step(h,x)
    m1 = 1.0;  m2 = 1.0;
    l1 = 1.0;  l2 = 1.0;
    g  = 9.8;

    M = blkdiag(m1*eye(2), m2*eye(2));
    b = [0; m1*g; 0; m2*g];

    qk = x(1:4);
    vk = x(5:8);

    % Solve for (vn, mu) with mu = h*lambda:
    %   M*(vn - vk) + h*b + J(qn)'*mu = 0
    %   c(qn) = 0,  where qn = qk + h*vn
    vn = vk;
    qn = qk + h*vn;
    [~, Jk] = constraints(qk, l1, l2);
    for iter = 1:10
        [c, J] = constraints(qn, l1, l2);

        % dc/dvn = h*J; constraint row divided by h to keep the matrix symmetric
        z = [M Jk'; J zeros(2)]\[-h*b - M*(vn-vk); -c/h];

        vn = vn + z(1:4);
        qn = qk + h*vn;

        if max(abs(constraints(qn, l1, l2))) < 1e-14
            break;
        end
    end
    %lambda = z(5:6)/h;

    xn = [qn; vn];
end

function [c, J] = constraints(q, l1, l2)
    q1 = q(1:2);
    q2 = q(3:4);
    d  = q2 - q1;

    c = [0.5*(q1'*q1) - 0.5*l1^2;
         0.5*(d'*d)   - 0.5*l2^2];

    J = [ q1',  zeros(1,2);
         -d',   d'        ];
end
