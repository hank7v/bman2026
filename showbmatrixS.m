for i=1:DIM
    for j=1:DIM
        set(BMATRIX{i,j},'string',char(simplify(b(i,j))))
    end
end
