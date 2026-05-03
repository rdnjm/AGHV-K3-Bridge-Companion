# Challenge 63: Absolute f_grav(N, alpha) Prefactor for the Sym^N(K3) D1-D5 Cubic Graviton Witten 3-pt at N=100

## Goal

Close the residual gap from C58 (which fixed only the protected RATIO
`A_W / A_0 = phi/2`) by assembling the absolute coefficient
`f_grav(N, alpha)` of the cubic graviton 3-pt function in the bulk
Witten diagram at the convention-fixed `N1 = N5 = 10` D1-D5 point,
using known D1-D5 SUGRA cubic-coupling data.

## Inputs

- IIB on `AdS_3 x S^3 x K3` dual to D1-D5 on `K3 x T^2`.
- `N = N1 N5 = 100`.
- Brown-Henneaux at `L = 1`: `c = 6 N1 N5 = 600`, `G_3 = 1/400`,
  `kappa_3^2 = 8 pi G_3 = pi / 50` (matches C40, C43).
- Effective AdS coupling `alpha = 1 / sqrt(c) = 1 / sqrt(600)`.

## Method

Five factors, each cited:

1. **6D SUGRA cubic vertex** `C_{hhh}` (Mihailescu hep-th/9910111,
   eq.(5.5)-(5.7)): for the lowest 1/2-BPS chiral primary `(k=1)` the
   on-shell cubic coupling on `AdS_3 x S^3` is
   ```
   C_{hhh}^{Mihailescu}(1,1,1) = 1 / (sqrt(2) * N).
   ```
2. **AdS_3 D-function at extremal kinematics** (Freedman-Mathur-Matusis-
   Rastelli hep-th/9804058, eq.(A.5); D'Hoker-Freedman hep-th/9905049
   sec.6): for `Delta_1 = Delta_2 = Delta_3 = 1`, `d = 2`,
   ```
   D_{1,1,1}(d=2) = pi/2.
   ```
   (Matches the `D_222 = pi/2` value used in C40 in the alternate
   convention.)
3. **Sym^N combinatorial factor** for cycle structure `(1,1,1)`
   (Lunin-Mathur hep-th/0103169 eq.(5.27); Pakman-Sever hep-th/0608004
   sec.4):
   ```
   G(1,1,1) = 1.
   ```
4. **`1 / sqrt(N)` extremal protection factor** (de Boer hep-th/9806104,
   Lunin-Mathur, Pakman-Sever).
5. **Brown-Henneaux gravitational coupling** `kappa_3 = sqrt(pi / 50)`.

Assembled formula:
```
f_grav(N, alpha)
   = kappa_3 * C_{hhh}^{Mihailescu} * D_{1,1,1} * G(1,1,1) * (1/sqrt(N))
   = sqrt(pi/50) * (1/(sqrt(2)*100)) * (pi/2) * 1 * (1/10)
   = pi^{3/2} / 20000.
```

Numerically `f_grav(100, 1/sqrt(600)) = 2.78416...e-4`.

## Fibonacci-defect-twined amplitude

```
A_W = f_grav(100, alpha) * (phi / 2)
    = (phi/2) * pi^{3/2} / 20000
    = 2.25244...e-4.
```

The protected ratio `A_W / A_0 = phi/2` is reproduced trivially
(this is the C58 protected ratio; C63 supplies the absolute prefactor
that C58 left as a generic constant).

## Standard normalization units

In units of `kappa_3^2 = pi/50`:
```
f_grav / kappa_3^2 ~ 4.431e-3,
A_W   / kappa_3^2 ~ 3.585e-3.
```

## Status

```
C63_F_GRAV_ABSOLUTE_PREFACTOR_ASSEMBLED_AT_N1_N5_10
```

The absolute Witten 3-pt prefactor is closed at the protected scalar
chiral-primary representative (k=1) for `N1 = N5 = 10` modulo the
`Pi_338` numeric Mukai marking gap (still open per C38/C44/C49/C50/C57).
That gap does not affect the k=1 absolute number assembled here, but
blocks the unconditional lift to higher KK modes and the same-K3
attractor-route check.

## Run

```powershell
python code\63_f_grav_n10_absolute_prefactor.py
```

## Output

- `code/63_f_grav_n10_absolute_prefactor.json`
