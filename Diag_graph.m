function Diag_graph
  clc;
  clear;

  #Метод Бройдена

  fid = fopen('output.txt', 'w');
  fclose(fid);

  diary output.txt
  #diary output3.txt


  #{
  A0=[4 -1 0; -1 5 -1; 0 -1 4];
  A1=[2 1 0; 1 2 1; 0 1 2];
  A2=[1 0 0; 0 1 0; 0 0 1];

  A_matrices = {A1, A2};

  lambdas=[1.6277; 4.0000; 7.3723];

  p_true = [-1; 2];
  #}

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

  for i = 1:length(p0_list)
    p0 = p0_list{i};

    tic;
    [p_sol, converged, iter] = broyden_method(p0, A0, A_matrices, lambdas, I, tol, max_iter);
    time_broyden = toc;

    fprintf("***Випадок: %s ***\n", labels{i});
    disp("Початкове p0: ");
    disp(p0);
    disp("Знайдене p:");
    disp(p_sol);

    err = norm(p_sol - p_true);
    fprintf("Похабка = %.4e\n", err);

    disp(["Збіглося: ", num2str(converged)]);
    disp(["Кількість ітерацій: ", num2str(iter)]);
    fprintf("Час: %.6f сек\n", time_broyden);

    B = A_p(p_sol, A0, A_matrices);
    eigvals = eig(B);
    disp("Власні значення");
    disp(eigvals);
    disp('');
    disp('');
    disp('');

  endfor

  diary off
  disp("Дані збережено!");



end


function A = A_p(p, A0, A_matrices)
  A = A0;
  for i = 1:length(p)
    A = A + p(i) * A_matrices{i};
  end
end


#{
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

#}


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


#Детермінант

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
  u_diag = diag(U);
  df = 0;
  for k = 1:n
    idx = [1:k-1, k+1:n];
    prod_u = prod(u_diag(idx));
    df += V(k,k) * prod_u;
  end
end

#F(p)

function Fval = F_exact(p, A0, A_matrices, lambdas, I)
  n = length(lambdas);
  Fval = zeros(n, 1);

  A = A_p(p, A0, A_matrices);

  for i = 1:n
    D = A - lambdas(i)*I;
    [~, U] = stable_lu(D);
    Fval(i) = my_det(U);
  endfor

end

#Якобіан

function J = exact_jacobian(p, A0, A_matrices, lambdas, I)
  m = length(p);
  n = length(lambdas);
  J = zeros(n, m);

  for j = 1:m
    A_deriv = A_matrices{j};

    for i = 1:n
      A = A_p(p, A0, A_matrices);
      D = A - lambdas(i)*I;
      J(i,j) = derivative_det(D, A_deriv);
    endfor

  endfor

end

#Метод Бройдена

function [p, converged, iterations] = broyden_method(p0, A0, A_matrices, lambdas, I, tol, max_iter)
  p = p0;
  Fval = F_exact(p, A0, A_matrices, lambdas, I);

  #B0 = Якобіан
  B = exact_jacobian(p, A0, A_matrices, lambdas, I);

  for k = 1:max_iter
    delta = -B \ Fval;

    p_new = p + delta;

    s = p_new - p;

    F_new = F_exact(p_new, A0, A_matrices, lambdas, I);

    y = F_new - Fval;

    den = s' * s;
    #{
    if (sqrt(den) < 1e-12) || (norm(F_new) < 1e-12)
        den = 1e-12;
    endif

    #}


    if sqrt(den) < 1e-12
        den = 1e-12;
    endif

    B = B + ((y - B*s) * s') / den;

    if norm(s) < tol
      p = p_new;
      converged = true;
      iterations = k;
      return;
    endif

    p = p_new;
    Fval = F_new;

  endfor

  converged = false;
  iterations = max_iter;

end














