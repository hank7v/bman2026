checkedNI=0;
for i=1:NImax
    if strcmp(get(SEQDT{i},'string'),'')
        if checkedNI==0
            NI=i-1;
            checkedNI=1;
        end
    end
end
clear checkedNI
