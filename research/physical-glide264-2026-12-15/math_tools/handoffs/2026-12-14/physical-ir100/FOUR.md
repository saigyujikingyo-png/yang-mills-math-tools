# 四种空间，离散取样，真热圆上端

这是本卷首选的充分条件。先用 [DISCRETE](DISCRETE.md) 的有限外推，再用第 91 轮的长区间结果。
关键在于对每段未采样的形状也能控制普通配分的**绝对**振幅。这里保留了不用长区间结果的较小门槛。

## 1　只测四项

把 [DISCRETE (19)](DISCRETE.md) 的 \(q\) 改为 \(32\)。
\(u_n=32^n u_0\)，\(D_n\) 仍指十项的最大值，证明中使用，不要求测得。
输入只取
\[
 \begin{split}
 A_n&=\frac{1024 C_{201}+1984 C_{111}+3009 C_{021}+C_{003}}{29791},\\
 H_N^+&=\sum_{0\le n<N} A_n,\qquad
 a=\frac{6018}{29791}.
 \end{split}                                                       \tag{30}
\]
此处 \(C_{ijk}\) 的三根空间倍率按 \(1,32,1024\) 的重数 \(i,j,k\) 给出，
三个热时长同样取这三个倍率，底长都是 \(u_n\)。
四轴置换去重后共十只普通盒。记 \(\mathcal Z_{ijk}\) 为四轴重数 \(i+j+k=4\) 的
同裸参数原 Haar 配分。等价地 \(31^4 A_n\) 是以下 \(\log\mathcal Z_{ijk}\) 的整数加权和沿原限序的极限。

| \(ijk\) | 301 | 211 | 202 | 121 | 112 | 031 | 022 | 103 | 013 | 004 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 权 | 32768 | 29696 | 1024 | 30816 | 1984 | -99297 | 3009 | 32 | -33 | 1 |

**条件定理。** 沿同一原提取，若
\[
                     \liminf_{N\to\infty}H_N^+/\log N<1 ,          \tag{31}
\]
则有 [DISCRETE 第 5 节 (26)](DISCRETE.md) 的原盒严格次立方幂，并有所有指定支撑相共同正隙。
若按四项最大值 \(D_n^+\) 计，在 (31) 左侧把 \(H_N^+\) 换成 \(\sum_{n<N}D_n^+\)
并将右侧换成 \(1/a=29791/6018\) 亦可。
这只是在一列离散尺度上的要求。没有证明原运行满足 (31)。

## 2　控制未测的六项

记
\[
 B_n^+=\frac{32768C_{300}+29696 C_{210}+30816 C_{120}
               +31775 C_{030}+32 C_{102}+95 C_{012}}{29791}.
\]
本节不沿用 (23) 中 \(B_n\) 的误差记号。以下 \(K_n\) 也只指证明中的上界，普通迹始终写成 \(K(t;\mathbf L)\)。
取 \(E_n,\Pi_n,P_z,S_z\) 同 [DISCRETE 第 3 节](DISCRETE.md)，\(q=32\)。
对 \(0\le z\le1\)，记
\[
 E_n(z\mathbf1)-E_{n+1}(z\mathbf1/q)= B_n(z)-A_n(z).
\]
右侧十个 \(C_{ijk}\) 的系数按 \(U^iV^jW^k\) 取自
\[
 (1-z/q)\sum_{l=0}^3 p^l r^{3-l},\quad
 p=\frac{(q-z)U+(z-1)V}{q-1},\quad
 r=\frac{(q-z/q)V+(z/q-1)W}{q-1}.
\]
\(A_n(z)\) 收入 (30) 四项的系数取负，\(B_n(z)\) 收入其余六项。
有
\[
    A_n(0)=A_n,\quad B_n(0)=B_n^+,\quad
    A_n(z)\ge0,\qquad B_n(z)\le(1+z/64)B_n^+.                      \tag{32}
\]
[有理复算](four.py) 按次数四的 Bernstein 系数逐个检查。
具体为每个四次乘积把四个仿射因子的 \(z\) 分开，各取 0 或 1，
在恰好 \(j\) 个 1 的组合上取平均，就得到第 \(j\) 个 Bernstein 系数。
四项的带负号系数均非正，另六项每项都不超过其零端值乘 \(1+j/256\)。
由于基函数非负，且这正是 \(1+z/64\) 的 Bernstein 系数，得 (32)。

还需控制未来终点。按 [第 93 轮 BOXES 第 1 节](../../2026-12-13/physical-cold93/BOXES.md)
在任一 \(q\) 去掉长轴的三个不等式，令 \(s=q^{-1}+q^{-2}+q^{-3},\,d=(q+1)/(q^2-q-1)\)。
在 \(q=32\) 时，
\[
 \begin{split}
 (1-d(6-s))b_n
     &\le ds F_n+\sum_{j=0}^2\frac{q-1}{q^{j+1}(q^2-q-1)}C_{2-j,j,1},\\
 b_n&\le \frac{3}{2q^2} F_n + A_n,\qquad
 F_N\le 10^N(F_0+6q^2 H_N^+).                                    \tag{33}
 \end{split}
\]
第一行系数由 \(q\) 本身决定，未沿用 \(q=16\) 的小数。
第二行首式逐个系数比较，末式用 (21) 的 \(F_{n+1}\le F_n+6q^2 b_n\)。

置 \(T_n=\sum_{i<n} B_i^+\)，\(U_N=1+|\Pi_0|+H_N^+\)。
在 \(E_n(\mathbf1)\) 和 \(E_n(\mathbf0)\) 上分别向 \(N\) 外推，
第 \(i\) 步的参数为 \(z=q^{n-i}\) 和 0。两式相减，(32) 给
\[
 \begin{split}
 \Pi_n&=\Pi_0+\sum_{i<n} A_i-T_n,\\
 0\le F_n&\le U_N-T_n+C_q q^{n-N}F_N
                    +\tfrac1{64}\sum_{i=n}^{N-1} q^{n-i} B_i^+ .
 \end{split}                                                       \tag{34}
\]
这里 \(A_i-A_i(z)\le A_i\) 已计入 \(U_N\)。末端用 \(E_N\) 的 Lipschitz 上端。
令 \(K_n=U_N+C_q12^{n-N}F_N\)。由 \(B_i^+\le T_{i+1}\)，
\(K_{i+1}\le12^{i+1-n}K_n\)，对 \(T_n/K_n\) 取最大值，得
\[
       \max_{n\le N}T_n/K_n\le1+
         \frac{12/64}{1-12/32}\max_{n\le N}T_n/K_n .
\]
系数精确为 \(3/10\)，故 \(T_n=O(K_n)\)。重回 (34) 得 \(F_n=O(K_n)\)。

取 \(m=\lfloor N/32\rfloor\)。因 \(10^{32}<12^{31}\)，由 (33) 有 \(K_m=O(U_N)\)。
十项在 \(A_n+B_n^+\) 中都以严格正权出现，得到
\[
                    F_m+\sum_{n<m}D_n=O_q(U_N) .                 \tag{35}
\]
这就消去了六个未测的项。把 [DISCRETE (23)](DISCRETE.md) 的终点换成 \(m\)，可得
\[
  R_n=\sup_{\mathbf z\in[0,q]^4}|E_n(\mathbf z)-\Pi_n|,
       \qquad \sum_{n<m}(R_n+D_n)=O_q(U_N) .                       \tag{36}
\]
这里 \(R_n\) 是外推误差，与原物理盒长 \(R\) 无关。

## 3　从格点到每一段内部

在 \(\{1,q\}^4\) 上 \(f_n=E_n\)。
若已知三根轴都取网格值 \(1,q,q^2\)，在另一轴上用
\[
 f_n(q^2)=(q+1)f_n(q)-q f_n(1)+(q-1)C_{ijk}(n)
\]
消去该轴的 \(q^2\)。按 \(q^2\) 的出现次数归纳，得
\(\max_{\{1,q,q^2\}^4}|f_n-\Pi_n|\le C_q(R_n+D_n)=:\delta_n\)。

逐轴从端点 \(1,q^2\) 作凸插值，给整个盒上的 \(f_n-\Pi_n\le\delta_n\)。
反向，给定目标 \(\mathbf v\in[1,q^2]^4\)，各轴的 \(q\) 都可写为
\(v_i\) 和某个端点的凸组合，\(v_i\) 的系数至少 \(1/(q+1)\)。
对四个坐标分别这样取割线，\(f_n(q\mathbf1)\) 由含 \(f_n(\mathbf v)\) 的组合上估，
其系数至少 \((q+1)^{-4}\)。其余项已有共同上端。
用 \(f_n(q\mathbf1)\ge \Pi_n-\delta_n\)，得
\[
   \epsilon_n:=\sup_{[1,q^2]^4}|f_n-\Pi_n|\le 2(q+1)^4\delta_n,
        \qquad\sum_{n<m}\epsilon_n=O_q(U_N).                       \tag{37}
\]
这里没有假定插值中未查的混合导数定号。

## 4　长区间只需控制绝对误差

选达到 (31) 的列，固定 \(0<\sigma<1\)，使 \(H_N^+\le\sigma\log N\)。
取 \(0<\alpha<(1-\sigma)/2\)。在 \(m/4\le n\le m/2\) 中分成连续的
\(\lfloor N^\alpha\rfloor\) 项一段，舍去余段。由 (37) 至少有一整段 \(I\) 满足
\[
      \sum_{n\in I}\epsilon_n\le O(N^{\alpha-1}\log N),\qquad
      \Pi_n\le\Pi_0+\sigma\log N .
\]
对任意 \(n\in I\) 及 \(2u_n\le u\le 2q u_n\)，用空间 \(u^3\)，
\(z(r)=\log Z(ru;u^3)\)。从 \(r=1/2\) 到 \(r=3\) 全部落在 (37) 的四维盒中。
令 \(F=\log Z(u^4)\)，\(b=u^4P(\infty,u,u,u)\)。由凸性及普通谱中一份首根，
\[
 \begin{split}
 0\le\Phi_2&:=z(2)-z(1)-z'(1)\le6\epsilon_n,\\
 b^2&\le e^b(e^b-1)^2\\
    &\le e^{z(1)}-2e^{z(2)}+e^{z(3)}
                      \le C N^\sigma\epsilon_n .
 \end{split}                                                       \tag{38}
\]
第二式每个普通指数 \(e^{r\lambda}\) 都给 \(e^\lambda(e^\lambda-1)^2\ge0\)，
最后一步先减相同 \(e^{\Pi_n}\)，再用 \(\epsilon_n=o(1)\)。
于是这些首尾相接的 \(\log(u/u_0)\) 区间上有
\[
 F\le\sigma\log N+O(1),\quad
 \sup b\le N^{-(1-\sigma-\alpha)/2+o(1)},\qquad
 \int e^F\Phi_2\,d\log u\le N^{-(1-\sigma-\alpha)+o(1)} .
\]
总长度 \(\asymp N^\alpha\)。这逐条满足
[第 91 轮 PLATEAU (9)](../../2026-12-13/physical-pressure91/PLATEAU.md)，
其中参数用 \(N\)，可取任何 \(0<d<\min(\alpha,(1-\sigma-\alpha)/2)\)。
该页定理在区间正中央给 \(b=O_A(N^{-A})\) 对每个固定 \(A\)。
这里调用的是实际压力上端，不以逐相正隙倒推热迹。

在中央的 \(u\) 取长宽比 \(M=N^4\)，用伸盒比较得
\[
             \log K(u;(Mu)^3)\le F+(M^3-1)b
                              \le\sigma\log N+O(1).
\]
因此 \(M\ge65536 K^3\) 对列上充分大的 \(N\) 成立。
只取一只充分大的有限盒，依 [DISCRETE 第 4–5 节](DISCRETE.md) 回传即证 (31) 所述结论。
这些估计没有给使 (31) 在真实轨道上成立的无条件输入。

## 5　独立通路和较小的门槛

不调用第 91 轮 PLATEAU 时，可由 (36) 及 \(\Pi_n\le\Pi_0+H_N^+\)
原样应用 [DISCRETE (24)–(26)](DISCRETE.md)，得到右侧为 \(1/19\) 的 (31)。
若已有 [第 92 轮 ROOF (R1)](../../2026-12-13/physical-spectral92/ROOF.md)
的全部输入，则可把 \(1/19\) 换成 \(\rho/(6+\rho)\)，
\(1.79\le\rho<3\pi/\mathrm B(1/2,1/4)\)。
确实在 (25) 后选 \(\sigma/\rho<d<(1-\sigma)/6\)，有 \(K\le M^\rho\)，
\(M=N^d\)。ROOF 第 6 节的有限重启给 \(K_{\rm end}\le M_{\rm end}/2^{23}\)，
[第 89 轮 LINEAR (11)](../../2026-12-13/physical-seed89/LINEAR.md)
给第 88 轮 (49) 的严格初值，仍可用同一原盒回传。
以 \(\rho=1.797\) 计，四项最大值之和除 \(\log N\) 的门槛超过 \(1.14\)。
