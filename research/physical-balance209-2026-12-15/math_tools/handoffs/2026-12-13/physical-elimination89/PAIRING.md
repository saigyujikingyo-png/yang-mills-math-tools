# 配对到各自的子群而保留重数

沿用 [AREA (15)](AREA.md) 的设定。空间边在 \([R,CR]\)，\(R\to\infty\)。首指数 \(B_{\rm vac}\) 仍为普通表的。对每个 \(L\in\mathcal A\) 固定一个张满 \(L\) 的三元组 \(w^L\)，记其**全谱**为 \(\mathcal E_L\)。令
\[
           \mathcal E^*(w)=
             \bigsqcup_{\substack{L\in\mathcal A\\w\in L^3}}\mathcal E_L.
\]
若同一个数出现多次，逐份计数。将这份并集与原 \(w\) 块按升序作匹配。有常数 \(c,\sigma,C'>0\)，对任意 \(1\le D\le cR\)，在两列之一第 \(i\) 项至多 \(D\) 时，另一列也有第 \(i\) 项，且
\[
        |E_i(w)-E_i^*(w)|\le C'\frac{D^2\log R}{R^2}.             \tag{18}
\]
对头 \(l(w)\) 项有更强的
\[
                      |E_i(w)-E_i^*(w)|\le e^{-\sigma R^2}.       \tag{19}
\]
常数可依赖表和 \(C\)，对所有 \(w\) 一致。任一 \(L'\) 的辅助表可同样与 \(\bigsqcup_L |L\cap L'|^3\mathcal E_L\) 比较，其中整数因子表示并集份数。这里给出的是能量配对，尚未识别各相的局域矩阵元。

## 一　只把长时矩用来相减

由 (15) 及其后说明，两列在 \(R\le t\le R^3\) 上的未归一正热迹只差 \(O(e^{-\sigma_0R^2})\)。除以共同的 \(e^{t B_{\rm vac}}\ge1\) 仍如此。另由 [PLATEAU (62)](../physical-scale88/PLATEAU.md)、[DUAL (28)](../physical-confinement86/DUAL.md)，时长 \(t\ge A\log R\) 的两列**各自**归一迹均有固定上界 \(B_0\)。这里无须在对数时长上得到面积精度的相减。

先证 (19)。记 \(l=l(w)>0\)。在时长 \(R^2\) 上取头 \(l\) 个热根 \(e^{-R^2 E_i}\)。各列其余热根之和至多 \(O(e^{-c_0 R^2})\)，用 [TRANSVERSE §1](../physical-flux88/TRANSVERSE.md) 的共同正分离和上述短时界。头 \(l\) 项的前 \(l\) 次幂和遂对应只差 \(O(e^{-c_1 R^2})\)，Newton 恒等式给两个首一多项式的系数也只差同阶。取半径 \(r=e^{-c_1 R^2/(2l)}\)，在一组根的所有半径 \(r\) 圆盘之并的每个连通分量边界上，该多项式模至少 \(r^l\)。必要时半径在 \([r,2r]\) 内微调以避开相切。由 Rouché 定理第二组根在每个分量计数相同，按序距离为 \(O(lr)\)。热根趋于一，取对数给 (19)。

## 二　把计数窗开到随盒长增加的能量

沿 [MULTIPLETS (75)](../physical-flux88/MULTIPLETS.md) 的核，改用 \(x=e^{-E/D}\)。写
\[
       l=\lceil A D\log R\rceil,\quad m=\lceil RD\rceil,\quad
       H(x)=\sum_{j=m}^{M}{M\choose j}x^j(1-x)^{M-j},\quad
       M=\lceil C_0 m\rceil .
\]
\(C_0\) 为充分大常数。两列各有 \(\sum x_i^l\le B_0\)。对 \(x\ge e^{-1}\)，有 \(1-H\le 2^m(1-e^{-1}/2)^M\le e^{-m}\)。全区间上则有一个关键的短矩上界
\[
              0\le H(x)\le e^{C_1 l}x^l,\qquad C_1=4(C_0+1).
\]
确实当 \(x\ge e^{-C_1}\) 时用 \(H\le1\)。更小时 \(l\le m/2\) 和 \(H\le2^M x^m\) 即足够。若全程用 \(2^M x^l\)，就会在计数误差里多付指数费。

欲比较在 \(E\le D\) 和 \(E+\epsilon\) 两处的累计数，取
\(\epsilon=C_2 D^2(\log R)/R^2\)。对充分大 \(R\) 有 \(\epsilon/D\le1\)。对应的两个 \(x\) 相距至少 \(e^{-2}\epsilon/D\)。与 (75) 一样取偶三角核转成 \(Q(x)\)，参数 \(n=\lceil2\pi e^2 D/\epsilon\rceil,\ p=\lceil C_3 l\rceil\)，在上、下窗分别满足 \(1-Q\le\rho,\ Q\le\rho,\ \rho=C_4 np4^{-p}\)，全区间 \(0\le Q\le1\)。

用 \(HQ\) 在两列相减。遗漏和虚报计数的误差总和至多
\(B_0[e^l(e^{-m}+\rho)+e^{C_1l}\rho]\)。幂系数绝对和 \(\le4\cdot3^M7^{pn+1}\)，没有 \(m\) 以下的次数。依次取 \(C_0\)，取 \(C_3\) 足够大使计数误差趋零，取 \(C_2\) 足够大、\(c\) 足够小，使 \(M\log3+(pn+1)\log7<\sigma_0 R^2/2\)。总次数 \(O(R^2)\) 用到的时长皆在 \([R,R^3]\)。总误差小于一后按整数去掉，交换两列即得 (18)。辅助表的两边计数逐块相加即可。
