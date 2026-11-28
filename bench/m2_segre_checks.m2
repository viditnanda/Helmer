-- Macaulay2 values for Helmer's Segre-class tests (tests/test_segre.py).
-- Helmer returns degrees [s_0, ..., s_N] by dimension; M2 prints sum_k s_k H^(N-k).
needsPackage "SegreClasses"; needsPackage "CharacteristicClasses";
R = QQ[x,y,z];
print segre(ideal(x,y), ideal 0_R);                 -- [1,0,0]
print segre(ideal(x^2+y^2+z^2), ideal 0_R);         -- [-4,2,0]
print segre(ideal(x^2,y), ideal 0_R);               -- [2,0,0]
print segre(ideal(x,y), ideal(y^2*z-x^3));          -- [2,0,0]
print segre(ideal(x), ideal(x*y));                  -- [1,1,0]
S = QQ[x,y,z,w];
print segre(ideal(x*z-y^2,y*w-z^2,x*w-y*z), ideal 0_S);   -- [-10,3,0,0]
print segre(ideal(x,y,z), ideal(x^2+y^2+z^2));            -- [2,0,0,0]
print segre(ideal(x,y), ideal(y^2*w-x^2*z));              -- [-1,2,0,0]
-- CSM classes of hypersurfaces (Helmer: csm_class(I, projective=True))
for f in {y^2*w-x^2*z, x*y*z*w, x^3+y^3+z^3, x^2*y^2+y^2*z^2+z^2*x^2-2*x*y*z*w} do print CSM ideal f;
-- expected [4,4,3,0], [4,6,4,0], [1,3,3,0], [4,3,4,0]
T = QQ[a_(0,0)..a_(2,2)];
print CSM ideal det genericMatrix(T,3,3);   -- [9,36,78,108,96,54,18,3,0]
