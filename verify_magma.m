// Independent Magma CAS verification of the high-distance GF(4)-linear
// Hermitian self-orthogonal codes in codes/*.txt.
F<w> := GF(4);
map_el := [F!0, F!1, w, w^2];

function LoadHSO(filename, m, n)
    lines := Split(Read(filename), "\n");
    rows := [];
    for line in lines do
        if #line eq 0 or line[1] eq "#" then continue; end if;
        toks := Split(line, " ");
        if #toks eq 0 then continue; end if;
        Append(~rows, [map_el[StringToInteger(t) + 1] : t in toks]);
    end for;
    return Matrix(F, m, n, &cat rows);
end function;

function HermConjTranspose(G)
    return Matrix(F, Ncols(G), Nrows(G), [G[i,j]^2 : i in [1..Nrows(G)], j in [1..Ncols(G)]]);
end function;

G := LoadHSO("codes/hso_56_22_dperp11.txt", 22, 56);
assert Rank(G) eq 22;
assert IsZero(G * HermConjTranspose(G));
C := LinearCode(G);
C_dual := Dual(LinearCode(Matrix(F, 22, 56, [G[i,j]^2 : j in [1..56], i in [1..22]])));
d_dual := MinimumWeight(C_dual);
printf "[MAGMA] hso_56_22_dperp11: HSO [56,22]_4, d(C^{perp_H}) = %o (expected 11), CRSS [[56,12,%o]]_2\n", d_dual, d_dual;
assert d_dual eq 11;

G := LoadHSO("codes/hso_99_22_dperp9.txt", 22, 99);
assert Rank(G) eq 22;
assert IsZero(G * HermConjTranspose(G));
C := LinearCode(G);
C_dual := Dual(LinearCode(Matrix(F, 22, 99, [G[i,j]^2 : j in [1..99], i in [1..22]])));
d_dual := MinimumWeight(C_dual);
printf "[MAGMA] hso_99_22_dperp9: HSO [99,22]_4, d(C^{perp_H}) = %o (expected 9), CRSS [[99,55,%o]]_2\n", d_dual, d_dual;
assert d_dual eq 9;

printf "ALL MAGMA CHECKS PASSED.\n";
quit;
