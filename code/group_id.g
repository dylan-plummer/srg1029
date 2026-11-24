one := One(GF(7));;
mat := function(a,b,c,s)
    return ImmutableMatrix(GF(7), [[1,0,a],[c,s,b],[0,0,1]]*one);
end;;
G := Group(mat(1,0,0,1),mat(0,1,0,1),mat(0,0,1,1),mat(0,0,0,2));;
P := SylowSubgroup(G,7);;
Print("regular group ",IdGroup(G)," Sylow 7-subgroup ",IdGroup(P),
      " exponent ",Exponent(P)," center order ",Size(Centre(P)),"\n");
QUIT;
