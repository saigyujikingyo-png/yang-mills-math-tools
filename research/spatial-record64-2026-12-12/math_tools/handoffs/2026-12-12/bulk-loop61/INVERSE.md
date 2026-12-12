# 在有限盒消去全部线性误差，再共同截断

沿用 [PROJECTION](../bulk-box60/PROJECTION.md)、[GAUGE](../bulk-box60/GAUGE.md)、[CUTOFF](../bulk-box60/CUTOFF.md) 的原 Wilson 作用、自由盒、内在 Coulomb 框架及原左乘导数。此页引入的反演只用于盒内计算方向。最终方向在盒壁以前已经为零，接触盒外的作用项没有被丢弃。以下常数只依群和固定盒倍数，\(\mathcal L_R=\log(2R)\)。

## 1　一次反演与共同截断

令 \(D\) 为半宽至少 \(5R\) 至多 \(C R\) 的四维立方盒，中心在 \(z\) 或距 \(z\) 有固定比例 \(R\) 的内部余地。取 \(\Omega_a\) 中的小 Coulomb 规 \(W\)，锚点 \(v_*\) 任取，令 \(V_e,A_e,F_f\) 同 [GAUGE](../bulk-box60/GAUGE.md)。假设 \(aR\mathcal L_R^2\ll1\)。这里的 \(a\) 为小连接上端。以 \(d,d_0\) 为盒内差分，\(H_D=(d_0d_0^*+d^*d)^{-1}d^*\) 为自由盒势。给定确定的 Lie 值一上链 \(K^0\)，各系数不随原场改变。按 [CUTOFF §1](../bulk-box60/CUTOFF.md) 定义 \(\mathcal B\)。令
\[
   K=(I-H_D\mathcal B)^{-1}K^0,\qquad D_1=K-K^0,\qquad
                        L_1=\mathcal B(K)-dD_1 .                    \tag{198}
\]
则 \(d^*L_1=0\)。由 (159)、(162) 的反射证明，\(H_D\) 的核至多 \(C U_3\)，对输出边取任意一阶差分至多 \(C U_4\)。对盒内足够远离边界的输出，后一界也可直接在周期延拓上读取。每个前缀伴随旋转与恒等相差至多 \(Ca\)，故 \(\mathcal B\) 在一范数和一致范数中的算子范数均为 \(O(a)\)。因此 \(H_D\mathcal B\) 在两种范数中均至多 \(CaR<1/2\)，(198) 可逆且光滑。记 \(M_1=\|K^0\|_{\ell^1}\)，则
\[
    \|K\|_1\le2M_1,\qquad
        \|D_1\|_1\le C aR M_1,\qquad
          \|\nabla D_1\|_1+\|L_1\|_1\le C a\mathcal L_R M_1.        \tag{199}
\]
此处 \(\nabla\) 是格点差分，范数只计两端均有定义的差分。对任意逐点非负表 \(b\)，若 \(|K^0|\le b\)，则
\[
    |D_1(e)|\le C a\sum_i U_3(e-i)b(i).
                                                                    \tag{200}
\]
确实每个 \(H_D\mathcal B\) 的核至多 \(C a U_3\)，有限偏移可吸收，\(U_3*U_3\le C U_2\le CR U_3\) 在此盒上成立，直接求 Neumann 级数即可。

令 \(\chi\) 为以 \(z\) 为中心半宽 \(2R\) 内为一、\(3R\) 外为零的光滑截断，支撑加两格仍在 \(D\) 内。若 \(z\) 不在盒中心，选盒时要求此支撑余地。对各维上链按位置乘同一截断。原正边左旋系数取
\[
            y_e=\operatorname{Ad}_{W_x^{-1}} (\chi K)_e,\qquad
                           Y=(y_e)_e,\qquad e=(x,x+\hat i).
\]
令 \(C_d=[d,\chi]\)，\(C_{\mathcal B}=[\mathcal B,\chi]\)。沿原作用变分，精确地有
\[
   Y S=\left\langle
      d(\chi K^0)-\chi L_1+C_d D_1-C_{\mathcal B}K,\ F
                            \right\rangle .                        \tag{201}
\]
因为 \(Y S=\langle d(\chi K)-\mathcal B(\chi K),F\rangle\)，展开即可。所有框架保持在当前点读数。下面给出较粗但足够的绝对值界，
\[
    |Y S-\langle d(\chi K^0),d A\rangle|
     \le C a^2\big(\|d(\chi K^0)\|_1+
                                   R^{-1}\mathcal L_R M_1\big).    \tag{202}
\]
证明用 \(|F|\le Ca,\ |F-dA|\le Ca^2\)。主项直接计。因 \(d^*L_1=0\)，\(\langle\chi L_1,F\rangle\) 的费用至多
\(C(a/R+a^2)\|L_1\|_1\)。在 \(C_d D_1\) 处，每项为截断的一个差分乘一个平移的 \(D_1\)，故
\[
        \|d^* C_d D_1\|_1
           \le C(R^{-2}\|D_1\|_1+R^{-1}\|\nabla D_1\|_1).
\]
这里各个分量的 \(d^*\) 正是若干带号的一阶后差，所需位移在内部。该项与 \(dA\) 配对付 \(Ca\) 乘上式，与余项配对付 \(Ca^2 R^{-1}\|D_1\|_1\)。最后 \(C_{\mathcal B}\) 的一范数算子上端至多 \(Ca/R\)。由 (199) 及 \(a R<1\)，得 (202)。

## 2　任意输入的散度

同样有
\[
                         |\operatorname{div}Y|\le C a M_1.          \tag{203}
\]
这条式子用到了与同色方向的正交性。对原边颜色 \(i\) 的导数，记 \(T_i\) 为 [GAUGE (165)](../bulk-box60/GAUGE.md) 中的搬运色。令 \(B_i=(\partial_i^{(V)}\mathcal B)(K)\)，只对前缀求导。写 \(b_f=\sum_{e\in f}|K_e|\)。由 (166) 和 [CUTOFF (180)](../bulk-box60/CUTOFF.md) 的逐点计算，
\[
   |B_i(f)|\le C b_f[U_3(f-i)+a U_3(v_*-i)],\qquad
   |\langle T_i,B_i(f)\rangle|
          \le C a b_f[U_2(f-i)+U_3(v_*-i)] .
\]
这里的 \(K\) 可取任意颜色，第二式的主项是 \(\langle T_i,[T_i,D]\rangle=0\)。对 (198) 微分得
\[
                \partial_i K=H_D B_i+
                    [(I-H_D\mathcal B)^{-1}-I] H_D B_i .
\]
第二项对 \(B_i\) 的核至多 \(C a U_2\)，由 (200) 及 \(U_3*U_3\le C U_2\)。在散度中，第一项先配 \(T_i\) 后求和，故用第二种上端；第二项可直接取绝对值。两者之和至多 \(C a\sum_f b_f\)，来自
\[
    \sup_{u,v}\sum_i U_3(u-i)U_2(v-i)\le C .
\]
该式可按 Hölder 取共轭幂 \(3/2,3\) 直接得到。剩余的输出框架项在 (165) 的主项同样与 \(T_i\) 正交，余项费用至多 \(C a\sum_i |K_{e(i)}|\)，其中 \(e(i)\) 是颜色所属原边。由 (199) 得 (203)。另由上述核界，\(K\) 及一阶导数在 \(\Omega_a\) 上均至多为固定幂的 \(R+M_1+1\)，故乘 [GAUGE (167)](../bulk-box60/GAUGE.md) 的 \(\tau\) 后可全域使用。

## 3　点源

当 \(K^0=G e_{z,\rm edge} T\) 时，\(G=(-\Delta)^{-1}\) 取无限格标量核，限制回 \(D\)。由同一 Fourier 核界
\[
               M_1\le C R^2,\quad
          \|d(\chi K^0)\|_1\le C R,\quad |K_e|\le C U_2(e-z).
\]
最后用 (200) 和 \(U_3*U_2\le CR U_2\)。取 \(X=\langle T,A_{z,\rm edge}\rangle\)，锚在其起点。若所有轴段上 \(A\) 的加性部分和的模至多 \(s_0\)，由 [CUTOFF (177)](../bulk-box60/CUTOFF.md) 和 (202)–(203) 有
\[
  |X-YS|\le C(s_0/R+a^2 R\mathcal L_R),\qquad
            |\operatorname{div} Y|\le C aR^2,\qquad |YX|\le C.       \tag{204}
\]
末式按 \(\sum U_3 U_2\le C\) 和 (166) 得到。此处全盒内的 \(\mathcal B\) 只在反演中出现，与原作用配对前的每一项均已经计入截断费用。
