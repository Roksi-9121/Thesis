function inverse_eigen_solver
  clc;
  clear;

  #Метод Ньютона

  n = 6;

  A0 = eye(n);


  A1 = [1 0 0 1 2 1;
        0 -1 0 0 1 4;
        4 1 0 2 1 2;
        0 0 0 0 4 1;
        0 6 0 0 4 1;
        1 0 0 0 0 0];

  A2 = [0 0 2 0 0 0;
        2 4 0 0 0 2;
        0 2 2 0 0 1;
        0 0 0 -2 0 1;
        1 0 2 0 0 1;
        0 0 0 2 0 0];

  A3 = [-2 1 0 0 0 0;
        1 0 0 1 0 1;
        0 0 1 0 0 0;
        0 1 0 0 1 1;
        0 1 0 0 1 1;
        2 0 1 0 0 1];

  A4 = [1 2 0 2 1 1;
        0 -2 1 0 0 0;
        2 1 0 0 1 0;
        0 2 0 0 0 1;
        1 0 0 2 0 1;
        0 1 0 2 0 1];


  A5 = [-1 2 0 2 1 1;
        0 4 1 0 0 0;
        2 1 0 0 1 0;
        0 0 0 0 0 1;
        1 0 0 2 0 1;
        0 1 0 2 0 1];

  A6 = [0 2 0 0 0 1;
        0 1 1 0 0 0;
        2 1 0 1 1 0;
        0 0 0 0 0 1;
        1 0 0 4 0 1;
        0 1 0 2 0 1];


  A_matrices = {A1, A2, A3, A4, A5, A6};

  lambdas = [39.4987;
  -13.5396;
  -10.0022;
   -0.1722;
    7.8353;
   17.3800];

  p_true = [1; 2; 1; -1; 4; 3];

  p0_list = {
    0.9 * p_true,
    0.95 * p_true,
    1.05 * p_true,
    1.1 * p_true,
    1.5 * p_true
  };

  labels = {
    "p0 = 0.9 * p_true",
    "p0 = 0.95 * p_true",
    "p0 = 1.05 * p_true",
    "p0 = 1.1 * p_true",
    "p0 = 1.5 * p_true"
  };


  tol = 1e-10;
  max_iter = 100;

  I = eye(size(A0));

  newton_iters = zeros(1,length(p0_list));
  newton_times = zeros(1,length(p0_list));

  for i = 1:length(p0_list)
    p0 = p0_list{i};


    tic;
    [p_sol, converged, iter] = newton_method(p0, A0, A_matrices, lambdas, I, tol, max_iter);
    time_newton = toc;

    newton_iters(i) = iter;
    newton_times(i) = time_newton;



    fprintf("***Випадок: %s ***\n", labels{i});
    disp("Початкове p0: ");
    disp(p0);
    disp("Знайдене p:");
    disp(p_sol);

    err = norm(p_sol - p_true);
    fprintf("Похабка = %.4e\n", err);

    disp(["Збіглося: ", num2str(converged)]);
    disp(["Кількість ітерацій: ", num2str(iter)]);
    fprintf("Час: %.6f сек\n", time_newton);

    B = A_p(p_sol, A0, A_matrices);
    eigvals = eig(B);
    disp("Власні значення");
    disp(eigvals);
    disp('');
    disp('');
    disp('');

  endfor

  disp("Дані збережено!");
  disp(newton_iters);
  disp(newton_times);

end;


function A = A_p(p, A0, A_matrices)
  A = A0;
  for i = 1:length(p)
    A += p(i) * A_matrices{i};
  end
end





#LU розклад для будь-якої матриці
function [L, U] = stable_lu(M)
  n = size(M, 1);
  L = eye(n);
  U = zeros(n);

  for k = 1:n

    for j = k:n
      U(k,j) = M(k,j) - sum(L(k,1:k-1) .* U(1:k-1,j)');
    endfor


    if abs(U(k,k)) < 1e-12
        U(k,k) = 1e-12;
    endif


    for i = k+1:n
      L(i,k) = (M(i,k) - sum(L(i,1:k-1) .* U(1:k-1,k)')) / U(k,k);
    endfor
  endfor
end


function d = my_det(U)
  d = prod(diag(U));
end

function df = derivative_det(D, D_prime)
  [L, U] = stable_lu(D);
  n = size(D,1);
  V = zeros(n);
  M = zeros(n);
  for r = 1:n
    for k = r:n
      V(r,k) = D_prime(r,k) - sum(M(r,1:r-1) .* U(1:r-1,k)' + L(r,1:r-1) .* V(1:r-1,k)');
    end
    for i = r+1:n
      denom = U(r,r);
      if abs(denom) < 1e-12
        denom = 1e-12;
      end
      M(i,r) = (D_prime(i,r) - sum(M(i,1:r-1) .* U(1:r-1,r)' + L(i,1:r-1) .* V(1:r-1,r)') - L(i,r)*V(r,r)) / denom;
    end
  end
  B = M * U + L * V;
##  rr=norm(B-D_prime);
  u_diag = diag(U);
  df = 0;
  for k = 1:n
    idx = [1:k-1, k+1:n];
    prod_u = prod(u_diag(idx));
    %%%%%ТУТ БУЛА ПОМИЛКА замість V(k,k) було B(k,k)
    df += V(k,k) * prod_u;
  end
end

function Fval = F_exact(p, A0, A_matrices, lambdas, I)
  n = length(lambdas);
  Fval = zeros(n, 1);
  for i = 1:n
    A = A_p(p, A0, A_matrices);
    D = A - lambdas(i) * I;
    [~, U] = stable_lu(D);
    Fval(i) = my_det(U);
  end
end

function J = exact_jacobian(p, A0, A_matrices, lambdas, I)
  m = length(p);
  n = length(lambdas);
  J = zeros(n, m);
  for j = 1:m
    A_deriv = A_matrices{j};
    for i = 1:n
      A = A_p(p, A0, A_matrices);
      D = A - lambdas(i) * I;
      J(i,j) = derivative_det(D, A_deriv);
    end
  end
end

function [p, converged, iterations] = newton_method(p0, A0, A_matrices, lambdas, I, eps, max_iter)
  p = p0;
  for k = 1:max_iter
    Fval = F_exact(p, A0, A_matrices, lambdas, I);
    J = exact_jacobian(p, A0, A_matrices, lambdas, I);
##    k=input('lk')
    delta = -J \ Fval;
    p = p + delta;
    if norm(delta) < eps
      converged = true;
      iterations = k;
      return;
    end
  end
  converged = false;
  iterations = max_iter;
end



