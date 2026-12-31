# 保留余弦亏量，把双横缝表的能量误差降至对数除以长边平方

2026-12-31。沿 [Omni](../physical-omni328/Omni.md) 的四维普通 S1 同史、峰列、归一、实际四体积、共同平台、双横空间缝、正热谱、真平移、完整重数与有限菜单限序，使用 [Twist (8)、(16)](../physical-diaglaw326/Twist.md) 的普通版和 [Skew §§4、6](../physical-secondlog327/Skew.md) 的角色连续性与实缝补全。记 \(H=\log Y\)，\(d_*=\inf_{k_i\ne0}d_i\)，空集取正无穷。固定任意 \(A>1\)。

## 1　结论

Omni (4) 可加强为
\[
 \boxed{\quad d_i^\psi\ge \min(d_*,AH)-C_A H/Y^2
   \qquad(i>K\ \text{或}\ \chi_i^\psi\ne1).\quad}               \tag{T1}
\]
使用 Twist (16) 中原有的固定 \(K\)，不依赖 \(A\)。因此若斜表中所述任一位置有 \(d\le A H\)，取 \(A+1\) 后有 \(d_*\le d+C_A H/Y^2\)。结合 [Edge (E8)](../physical-omni328/Edge.md)，在普通表某一横行内，能量不超过 \(d+C'_A H^3/Y^2\) 的非平凡根至少 \(c_A H^2\) 份且有 \(c_A H\) 个不同纵整数。两处常数可不同。

## 2　保留小点的矩，而不逐次取绝对值

取 \(E>2A+100\)，按 Omni §2 先放大固定整数 \(D\ge5\)，给定 \(H\le s\) 及整数 \(q>D\) 满足
\[
                         q\le Y/(D^2s).
\]
本页只用最简频率 \(\pm1/q\)，无需限制 \(q\) 的其余约数。令 \(t=s(1+j/n),\ n=\lfloor sH\rfloor,\ 0\le j\le n\)。取基点 \(0\le d_0\le A H\)，定义
\[
 x(d)=\exp[(s/n)(d_0-d)],\quad x_i^\psi=x(d_i^\psi),\quad
 b_a=x(Dd_a^0(Y/D))\ (1\le a\le K),\quad
 c_i=1-\cos(2\pi k_i/q).
\]
缺位 \(b_a=0\)。这些实节点都在 \([0,e^{2A}]\)，普通表写 \(x_i=x_i^0\)。记 \(J^\psi=\{i:\nu_i^\psi\ge aY/2\}\)，这里 \(a\) 为原压强归一斜率。对下表三组数据，有
\[
 \sum_{x\in\mathcal X} x^{n+j}
   =\sum_{b\in\mathcal B} b^{n+j}
     +\sum_{i\in\mathcal I} c_i x_i^{n+j}
     +O(Y^{-(E-2A)s}).                                            \tag{T2}
\]

| \(\mathcal X\) 计全部重数 | \(\mathcal B\) | \(\mathcal I\) |
|---|---|---|
| \(x_i^\psi,\ i\in J^\psi\) | 全部 \(b_a\) | 普通表 \(k_i\ne0\) |
| \(x_i,\ i\in J^0,\ \ell_i=0\) | 全部 \(b_a\) | 普通表 \(k_i\ne0,\ \ell_i=0\) |
| \(x_i,\ \ell_i=L\ne0\) | 空 | 普通表 \(k_i\ne0,\ \ell_i=L\) |

**核查。** 由 Omni (5) 的证明，\(F_t(\pm1/q,\omega)=C_t+O(Y^{-Es})\) 一致于全部实横角。Twist (16) 将 \(C_t=H_Z(Dt,Y/D)\) 截至前 \(K\) 份，误差 \(O(Y^{-Es})\)，因 \(\log(Y/D)\ge H/2\) 且 \(D\) 可在 \(E\) 后增大。将两种频率平均，再由 \(F_t(0,\omega)\) 减去这一平均，恰剩 \(\sum c_i e^{-t d_i}e(\omega\cdot\ell_i)\)。第三行直接取非零横 Fourier 系数。

第一行用 \(\omega=0\)。无时间缝斜表换回普通表的费用至多 \(2M_Z^0(Y,t)\ll e^{-cY\log t}\)。因 \(H\le s\le Y/D^2\)，\(\log s/s\) 递减给 \(Y\log t\ge (D^2/2)sH\)。再由 Twist (8) 把该斜表截到 \(J^\psi\)，误差 \(O(e^{-c(t-v)Y})\)，\(v\) 固定。第二行取横零系数，在普通表 \(F_t(0,0)\) 的截断式中减去全部横标非零项即可。横标非零且不在 \(J^0\) 的一时总权有界，延时多付 \(e^{-(t-1)aY/2}\)。因此无需估计未扣除的整个平台。最后乘 \(e^{td_0}\le Y^{2As}\)，得 (T2)。

以下只要求 \(c_i>0,i\in\mathcal I\) 时 \(d_i\ge d_0\)。于是这些点在 \([0,1]\)，且
\[
                  \sum_{i\in\mathcal I}c_i x_i^n\ll Y^A           \tag{T3}
\]
由 \(x_i^n=e^{-s(d_i-d_0)}\le e^{d_0-d_i}\) 和一时非平凡总权。若一开始将 (T3) 当作 (T2) 每一阶的无结构误差，合并多项式时会多付其系数范数。

## 3　统一的端点和计重引理

记 \(N=\lfloor n/4\rfloor\)，\(R(x)=T_N(2x-1)\)，其中 \(T_N\) 为 Chebyshev 多项式。对 \(0\le x\le1\)，\(|R(x)|\le1\)。幂基范数 \(\|R\|_1\le 9^N\) 可由 Chebyshev 递推先取 \(3^N\)，后作一次仿射代换得到。对任何次数至多 \(2K\)、系数范数 \(O_{A,K}(1)\) 的实多项式 \(P\)，将 (T2) 按 \(R^2P^2\) 合并，次数 \(2N+4K\le n\)，得
\[
 \sum_{x\in\mathcal X} x^n R(x)^2P(x)^2
 \le\sum_{b\in\mathcal B} b^n R(b)^2P(b)^2
            + C Y^A\|P\|_1^2+O(Y^{-20s}).                        \tag{T4}
\]
在 \(c_i\) 那一笔先求值再用 (T3)，其余指数误差才乘 \(9^{2N}\|P\|_1^2\)。

令 \(h_0=C_1/s^2\)，\(\rho=h_0/(20K+20)\)。预先指定任意大固定 \(M\)，再选充分大的 \(C_1\)。于晚层，在 \(x\ge1+h_0/2\)
\[
 R(x)=\cosh(N\operatorname{arcosh}(2x-1))
       \ge \tfrac12 e^{c N\sqrt{h_0}}\ge Y^M,                    \tag{T5}
\]
因为 \(N\ge sH/8\)，且 \(h_0=o(1)\) 一致成立。下文可固定 \(M>2A+20K+30\)。

**位置。** 取 \(P(x)=\prod_{b\in\mathcal B}(x-b)\)，空积为一。由 (T4)–(T5)，每一份 \(x\ge1+h_0\) 至某个 \(b\) 的距离小于 \(\rho\)，否则左端至少 \(Y^{2M}\rho^{2K}\)，而 \(\rho\gg_K Y^{-2}\)。若 \(\mathcal B\) 为空，此段无根。

**重数。** 若 \(\mathcal X\) 在 \(x\ge1+h_0\) 有 \(K+1\) 份，选取这几份和全部比较节点。在这些点的不同位置上插值下列实函数。取固定光滑截断 \(0\le\varphi\le1\)，在 \(({-}\infty,1/2]\) 取零，在 \([1,\infty)\) 取一，令
\[
 g(x)=\begin{cases}
 0,&x\le1+h_0/2,\\
 \varphi((x-1)/h_0)\, x^{-n/2}/R(x),&x>1+h_0/2 .
 \end{cases}
\]
对 \(0\le j\le2K\)，有
\[
                 \|g^{(j)}\|_\infty
       \ll_{K,j} Y^{-M}(1+n+N/h_0+1/h_0)^j .                    \tag{T6}
\]
确实 \(R\) 的全部 \(N\) 个根都在 \((0,1)\)。在该段对倒数逐因子求导，除回 \(1/R(x)\) 后第 \(j\) 阶导的模至多 \(j!\binom{N+j-1}{j}(2/h_0)^j\)。另两项逐次至多损失固定倍的 \(1+n\) 和 \(1/h_0\)。因 \(n\le YH\) 且 \(1/h_0\le Y^2\)，(T6) 在这些阶均为 \(O(Y^{-A-10})\)。Newton 差商中值公式及所有插值点在 \([0,e^{2A}]\) 给次数至多 \(2K\) 的插值多项式 \(P\)，\(\|P\|_1\ll_{A,K}Y^{-A-10}\)。同一点只插值一次，(T4) 仍逐份计重。所选每个原节点贡献一，每个比较节点贡献至多一，其余原节点贡献非负。于是 \(K+1\le K+o(1)\)，矛盾。证明全程没有使用节点分离半径。

## 4　传递普通最低纵根

取 \(q=D+1\)，\(s=Y/(2D^2q)\)，\(d_0=\min(d_*,AH)\)。(T3) 的支撑条件成立。第一行任意空间缝在 \(x\ge1+h_0\) 的根至多 \(K\) 份，且均在固定的 \(K\) 个比较点的 \(\rho\) 邻域。低能根自动在 \(J^\psi\)，因 \(d_0\le AH<aY/2\)。选 \(b_*\in[1+2h_0,1+3h_0]\) 距所有比较点至少 \(3\rho\)，则所有表共用空隙 \((b_*-\rho,b_*+\rho)\)。普通表在 \(x>b_*\) 必有 \(k=0\)，由第三行的空比较表还必有 \(\ell=0\)。

按 Skew §4，在共同空隙取连续函数由零升至一，得到选中节点的角色和。具体将选择函数写成 \(p=e^{-d}\in[0,1]\) 的连续函数 \(f(p)\)，因其在零附近恒为零，\(f(p)/p\) 可一致多项式逼近。由 Skew (3) 得本层 \(\sum_i p_i^\psi\) 有与 \(\psi\) 无关的有限上端。对 \(\beta=0,(1/b,v/b)\)，\(v=0,e_1,e_2\)，正整数 \(b\ge2\)，Skew (3)、(8) 使各插入读数沿 \(\psi\) 的线段连续补全。选中的角色和只取至多 \(K\) 个 \(b\) 次单位根之和，故恒定。普通表全部为平凡角色，于是每个斜表各份在三个生成元上皆取一。穷尽 \(b\) 并用 Skew §6 即得实缝版本。因 \((n/s)\log(1+3h_0)\ll_A H/Y^2\)，得 (T1)。

## 5　零横行在更窄窗口内的二择一

设 \(d_L\le AH\) 且 \(L=0\)，按 [Edge](../physical-omni328/Edge.md) 约定 \(d_L\) 只数 \(k\ne0\)。给定
\[
 C_A H/Y^2\le\delta\le1/H,\qquad s_0=\sqrt{H/\delta},\qquad
 Q=Y/(D^2s_0).
\]
可在 Edge 原定的 \(E,D\) 再放大一次，使其也满足本页要求。对任一原模 \(q\in\mathcal Q\)，若该模所有非零余类均没有 \(d_i\le d_L+\delta/8\) 的零横根，则
\[
           \#\{i:\ell_i=0,\ d_i\le d_L+\delta/16\}\le K .           \tag{T7}
\]
左边包括 \(k_i=0\) 的各份。

**常数兼容。** 为用 (T2) 第二行，先按本页在 \(A+1\) 选独立的 \(E',D',C_1\)，再固定 \(B_1\) 使 \(B_1^2\ge32C_1\)。用 \(s=B_1s_0\)，\(d_0=d_L+\delta/8\)。Edge 的 \(D\) 取到 \(D>D'\) 且 \(D^2\ge B_1(D')^2\)，于是 \(D'<q\le Y/((D')^2s)\)，(T2) 用 \(D'\) 作比较倍数。按反设有 (T3)。凡 \(d_i\le d_L+\delta/16\) 的根都有
\[
       x_i\ge 1+\frac{s\delta}{16n}\ge1+\frac{\delta}{16H}
            \ge1+C_1/s^2 .
\]
第 3 节的重数结论即得 (T7)。若 (T7) 左端超过 \(K\)，每个所选模数都有可用表在 \(\delta/8\) 内命中。Edge 的阈值 \(b\in[1/8,1/4]\) 因此始终有 \(l_b\ge1\)，其余证明不要求参考表恰好含最低根。故 [Audit](Audit.md) 中按可用表的缩窗结论也适用于这一情形。没有把一张表中最多 \(K\) 个低根直接视作普通全零角色。

## 6　增加有限热时读数，提高最低纵根的判别精度

Omni (16a) 只读两张表。若允许 \(O_A(Y)\) 对普通表的各前 \(K\) 份，可把误差减至 \(O_A(H^3/Y^2)\)。先按第 2 节取 \(E,D\)，选 \(0<\lambda<1/(12D^2)\)，令
\[
 s=\lambda Y/H,\qquad n=\lfloor sH\rfloor,\qquad
 t_j=s(1+j/n),\qquad
 T_{\lfloor n/2\rfloor}(2x-1)^2=\sum_{j=0}^n f_j x^j .
\]
用 Omni §5.1 的
\[
 R_t(Y)=\sum_{i\le K}e^{-Y d_i^0(t)}
           -\sum_{i\le K}e^{-(Y/D)d_i^0(Dt)},\qquad
 S(z)=\sum_{j=0}^n f_j e^{zt_j}R_{t_j}(Y).
\]
记 \(\Gamma\) 为集合 \(\{z\in[0,AH]:S(z)\ge Y^{A+1}\}\cup\{AH\}\) 的下确界。则
\[
      0\le \Gamma-\min(d_*,AH)\le C_{A,\lambda}H^3/Y^2.          \tag{T8}
\]
不要求 \(S(z)\) 单调。全部 \(z\) 共用同一批首谱读数，实际上 \(S\) 为 \(e^{sz/n}\) 的有限多项式。

**证明。** 对 \(Q=\lceil4H\rceil\)、\(Q\le q<2Q\)，第 2 节的换基和双频率平均在全部 \(t_j\) 成立。从 \(F_{t_j}(0,0)\) 及 \(C_{t_j}\) 换轴到热时 \(Y,Y/D\)，用 Twist (16) 截至前 \(K\) 份，误差 \(O(Y^{-Es})\)，因 \((Y/D)\log s\gg YH/D\) 而 \(EsH=E\lambda Y\)。合并系数 \(\sum|f_j|\le9^n\) 后一致于 \(0\le z\le AH\) 有
\[
 S(z)=\sum_{k_i\ne0}c_i e^{s(z-d_i)}
     T_{\lfloor n/2\rfloor}\left(2e^{(s/n)(z-d_i)}-1\right)^2
                    +O(Y^{-20s}).                               \tag{T9}
\]
当 \(z\le d_*\)，正和至多 \(CY^A\)，理由同 (T3)。若 \(d_*\le AH\)，一时可和保证取到，且由 [Full (F1)](../physical-subarc320/Full.md) 有 \(0<|k_*|\le Y^2\)。这段连续模数的最小公倍数至少 \(\prod_{q=Q}^{2Q-1}q/(Q-1)!\ge2^{Q-1}>Y^2\)。取不整除 \(k_*\) 的一个模数，该份有 \(c_i\ge8/q^2\)。若 \(z\ge d_*+C_1 H/s^2\)，该份的节点至少 \(1+C_1/s^2\)，由 (T5) 足以使 (T9) 超过 \(Y^{A+1}\)。其余项非负。因 \(H/s^2=H^3/(\lambda^2Y^2)\)，得 (T8)。

**次根分开时的压强读法。** 保留 Omni (16b) 的 \(Y\Delta\le AH,\ w_2(s)\ge\rho>0\)，第 2 节的 \(E,D\) 改按 \(2A\) 选取，再要求 \(\lambda<\rho/[8D^2(2A+\log9)]\)。对上述同一组 \(t_j\)，用
\[
 S_B(z)=\sum_{j=0}^n f_j e^{zt_j}
                  [e^{Y B(t_j)}-e^{(Y/D) B(Dt_j)}].
\]
令 \(\Gamma_B=\inf(\{z\in[0,AH]:S_B(z)\ge Y^{2A+1}\}\cup\{AH\})\)，则
\[
                  |\Gamma_B-\min(w_*,AH)|\ll_{A,\lambda,\rho}
                                      H^3/Y^2.                   \tag{T10}
\]
确实沿 Omni (16b) 的 [R2](../../2026-12-12/physical-thermal85/ROOTS.md) 比较，在 \(s\le t\le2s\) 有 \(w_2(t)\ge\rho/4,\ w_2(Dt)\ge\rho/(4D)\) 于晚层成立。由 \(0\le YB(t)\le Y\Delta/t=o(1)\)，
\[
 e^{Y\Delta t}R_t(Y)=e^{Y B(t)}-e^{(Y/D)B(Dt)}
                         +O_K(e^{-\rho Y/(4D^2)}).
\]
把误差乘 \(9^n e^{2sAH}\)，由 \(\lambda\) 的选择得到 \(S_B(z)=S(z+Y\Delta)+o(1)\) 一致于 \(0\le z\le AH\)。应用 (T9) 的两侧判据，临界位置为 \(d_*-Y\Delta=w_*-B(Y)\)，截到 \([0,AH]\) 后与 \(\min(w_*,AH)\) 至多相差 \(B(Y)\le\Delta/Y\le AH/Y^2\)。即得 (T10)。此处仍要求足够的指数精度，不能把括号的两个指数换成无速率的首项。
