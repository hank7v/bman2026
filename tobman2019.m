% script own symbolic variables
syms L FF Fp F tp tpp

% this command determines the number of intervals NI, 
checkNI
for i=1:NI
    G(i,1)=str2sym(get(SEQGX{i},'string'));
    G(i,2)=str2sym(get(SEQGY{i},'string'));
    G(i,3)=str2sym(get(SEQGZ{i},'string'));
    dt(i)=str2sym(get(SEQDT{i},'string'));
    s(i)=str2num(get(SEQPI{i},'string'));
end

% definition of the tt array, containing tt1,tt2, tt3,...,ttNI symbolic variables...
% NOTE that hete the indices run from 1 to NI instead of 0 to n as in the
% documentation. In all the formulas the indices were replaced accordingly.  
%tt1=0;
tt=sym('tt',[1 NI+1]);

%
% computation of the integrals functions
%
for m=1:DIM
    % computation of the inner integral functions
    for i=1:NI
        Fp(i,m)=int(G(i,m),tpp,0,tp-tt(i));
    end
    disp(['indefinite integrals Fp(' num2str(m) ') computed:']);
    for i=1:NI-1
        F(i,m)=int(G(i,m),tpp,0,tt(i+1)-tt(i));
    end
    disp(['definite integrals F(' num2str(m) ') computed: ']);
end
disp(Fp);
disp(F);

%
% computation of b matrix
%
for m=1:DIM
    for n=1:DIM
        % the outer integral in dtprime
        for i=1:NI
            if i==1
                % contribution from for the first interval contains only
                % the indefined Fp, as there are not previous intervals
                % computed
                b(m,n)=L^2*int(Fp(1,m)*Fp(1,n),tp,tt(i),tt(i+1));
            else
                % contribution from the other intervals
                FF(m)=0;
                FF(n)=0;
                % the sum of terms in the inner intergals in dt''
                % for 1,2,...,i-1 we have defined integrals F
                for j=1:i-1
                    FF(m)=FF(m)+F(j,m)*s(j);
                    % only if n~=m we have to compute also the other term
                    FF(n)=FF(n)+(n~=m)*F(j,n)*s(j);
                end
                % and for j=i we have the contribution of the indefined
                % undefinde interval Fp, as the last
                FF(m)=FF(m)+Fp(i,m)*s(i);
                FF(n)=FF(n)+(n~=m)*Fp(i,n)*s(i);
                b(m,n)=b(m,n)+L^2*int(FF(m)*FF(n),tp,tt(i),tt(i+1));
            end
        end
        disp(['b(' num2str(m) ',' num2str(n) ') computed by tti i=1,....n-steps: ' char(simplify(b(m,n)))]);
        pause(1);
    end
end

% replacing indefined intervals with the true ones
syms ett
ett(1)=0;% t0=0
for i=2:NI+1;
    ett(i)=ett(i-1)+dt(i-1);
end

for i=1:NI+1
    for m=1:DIM
        for n=1:DIM
            b(m,n)=subs(b(m,n),tt(i),ett(i));
        end
    end
end

% displayng b-matrix in symbolic form
disp('The final b matrix in the symbolic form')
disp (simplify(b))
getsymsfromb
