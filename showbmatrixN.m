notevaluable=0;
% computation the numerical values
% d=20000;
% D=50000;
% Gdx=20;
% Gdy=20;
%L=sqrt(7*1E-14);
%L=2.6751*1E-7;
% displayng the b-matrix numerical values
disp('The b matrix numerical values')
disp(subs(b))

mystr='string';
for i=1:NBSYMS
    if ~strcmp(get(BSYMS{i},mystr),'')
        eval ([get(BSYMSL{i},mystr) ' = ' get(BSYMS{i},mystr) ])
    else
        notevaluable=1;
    end
end

if notevaluable==0
    for i=1:DIM
        for j=1:DIM
            %set(BMATRIX{i,j},'string',char(subs(b(i,j))))
            set(BMATRIX{i,j},'string',num2str(double(subs(b(i,j))),'%0.0f'))
        end
    end
else
    for i=1:DIM
        for j=1:DIM
            set(BMATRIX{i,j},'string','NOT NUM EVALUABLE')
        end
    end
    notevaluable=1;
end

