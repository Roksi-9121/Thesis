function sturm
  clc;
  clear;


  #Ньютона для задачі Штурма Ліувілля

  n = 20;
  h = pi/(n+1);

  A0 = zeros(n);

  for i = 1:n
      A0(i,i) = 2;
  end

  for i = 1:n-1
      A0(i,i+1) = -1;
      A0(i+1,i) = -1;
  end

  A0 = A0 / h^2;

  A_matrices = cell(1,n);

  for k = 1:n
      Ak = zeros(n);
      Ak(k,k) = h^2;
      A_matrices{k} = Ak;
  end

  lambdas=[2.916926278337695e+00,
   9.267854141258082e+00,
   1.780779293186444e+01,
   2.804270210952616e+01,
   3.961366554942929e+01,
   5.221119933208958e+01,
   6.554857619548176e+01,
   7.935063510638153e+01,
   9.334819399879196e+01,
   1.072744883735988e+02,
   1.208618270188750e+02,
   1.338373612121193e+02,
   1.459171247485465e+02,
   1.567968125088874e+02,
   1.661343486779913e+02,
   1.735072161099037e+02,
   1.782740054703911e+02,
   1.898199916386950e+02,
   2.229542260951891e+02,
   2.933619917638161e+02];

  for i=1:n
    p_true(i,1)=exp(3*i*h);
  end;


  p0_list = {
    0.90 * p_true,
    0.95 * p_true,
    1.05 * p_true,
    1.1 * p_true
  };

  labels = {
    "p0 = 0.90 * p_true",
    "p0 = 0.95 * p_true",
    "p0 = 1.05 * p_true",
    "p0 = 1.1 * p_true"
  };

  tol = 1e-5;
  max_iter = 200;

  I = eye(size(A0));

  newton_iters = zeros(1,length(p0_list));
  newton_times = zeros(1,length(p0_list));
  newton_errors = zeros(1,length(p0_list));

  for i = 1:length(p0_list)
    p0 = p0_list{i};

    tic;
    [p_sol, converged, iter] = newton_method(p0, A0, A_matrices, lambdas, I, tol, max_iter);
    time_e = toc;

    newton_iters(i) = iter;
    newton_times(i) = time_e;

    fprintf("***Випадок: %s ***\n", labels{i});
    disp("Початкове p0: ");
    disp(p0);
    disp("Знайдене p:");
    disp(p_sol);

    err = norm(p_sol - p_true);
    fprintf("Похабка = %.4e\n", err);

    newton_errors(i) = err;

    disp(["Збіглося: ", num2str(converged)]);
    disp(["Кількість ітерацій: ", num2str(iter)]);
    fprintf("Час: %.6f сек\n", time_e);


    B = A_p(p_sol, A0, A_matrices);
    eigvals = eig(B);
    disp("Власні значення");
    disp(eigvals);

  endfor

  disp(newton_iters);
  disp(newton_times);
  disp(newton_errors);
  disp("Кінець!");

end;


function A = A_p(p, A0, A_matrices)
  A = A0;
  for i = 1:length(p)
    A += p(i) * A_matrices{i};
  end
end





#LU розклад для тридіагональної матриці
function [L_diag, L_sub, U_diag, U_super] = lu_tridiagonal(a, d, c)
  n = length(d);
  L_diag = ones(n, 1);
  L_sub  = zeros(n-1, 1);
  U_diag = zeros(n, 1);
  U_super = zeros(n-1, 1);

  U_diag(1) = d(1);
  if abs(U_diag(1)) < 1e-12
    U_diag(1) = 1e-12;
  end

  for i = 2:n
    if abs(U_diag(i-1)) < 1e-12
        U_diag(i-1) = 1e-12;
    end
    L_sub(i-1) = a(i-1) / U_diag(i-1);
    U_diag(i) = d(i) - L_sub(i-1) * c(i-1);
    if abs(U_diag(i)) < 1e-12
        U_diag(i) = 1e-12;
    end
  end
  U_super = c;
end

function [L, U] = stable_lu(M)
  n = size(M, 1);
  a = zeros(n-1, 1);
  d = zeros(n,1);
  c = zeros(n-1, 1);

  for i = 1:n
    d(i) = M(i, i);
    if i < n
      c(i) = M(i, i+1);
      a(i) = M(i+1, i);
    endif
  endfor

  [~, L_sub, U_diag, U_supper] = lu_tridiagonal(a, d, c);

  L = eye(n);

  for i = 2:n
    L(i, i-1) = L_sub(i-1);
  endfor

  U = diag(U_diag);

  for i = 1:n-1
    U(i, i+1) = U_supper(i);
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



