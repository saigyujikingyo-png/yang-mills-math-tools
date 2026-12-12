# 扭转迹中访问过中心井的部分

采用 [LEVEL (D41)](../small-coulomb81/LEVEL.md) 的全部原格约定、\(\lambda_0,\lambda_\chi,\delta_\chi,A_\chi,A_{i,J},S_i,T_i\)，以及 [DIRECTION (D50)](../small-coulomb81/DIRECTION.md) 的
\[
           S=\min_i S_i,\qquad T_{\rm req}=S\max_i T_i/S_i .
\]
群可为任意紧连通简单群，包括有限中心商。\(h=\beta^{-1/2}\)，\(4\le L_i\le L=h^{-o(1)}\)，\(n\) 至多为 \(1/h\) 的任一固定多项式，\(P\) 是 \(L,1+|\log h|\) 的逐处可变固定多项式。以下只用未标记的真 Wilson 核。

记 \(\mathfrak d_\epsilon\) 是把 [ROOTS (1019)](../small-flat71/ROOTS.md) 中的边弦距换为同一原度量测地距的量，\(\mathfrak d=\min_\epsilon \mathfrak d_\epsilon\)。两种距离全局可比。选
\[
 \frac3{50}\le\alpha\le\frac1{10},\qquad
 0<\tau<\min\{1/30,7\alpha/20\},\qquad
 w_*=h^\alpha,\quad R=w_*^{9/10},\qquad
 \mathcal D=\{\mathfrak d\le R\},\quad\mathcal O=\mathcal D^c .
                                                                    \tag{E24}
\]
上下两层各用自己的中心井，保留整张空间表及全部 Gauss 变换。则
\[
 \boxed{\quad
   nh\ge(1+h^\tau)T_{\rm req}\quad\Longrightarrow\quad
  \frac{Z_\chi(B_h)-Z_\chi(1_{\mathcal O} B_h1_{\mathcal O})}{Z_0(B_h)}
                       =n\delta_\chi(1+O_D(h^D))
                          \quad\text{对每个固定 }D>0 .
 \quad}                                                           \tag{E25}
\]
这里 \(Z_\chi\) 按 [TWIST (12)](../spatial-clock77/TWIST.md) 读真实末缝 \(1-\operatorname{Re}\chi\)，\(Z_0\) 是平凡特征迹。左端分子为所有**至少访问一次** \(\mathcal D\) 的正路径积分。其余路径仍在下层原核中，特别允许不可提升的磁分支。

## 1　只提升访问过井的迹

先按 [LIFT (D37)–(D40)](../small-coulomb81/LIFT.md) 对全部电相对元和磁面取 \(h^{1/3}\) 截断，使用相应单边电分母。记下层截断核为 \(B_a\)，上层只留单位支的核为 \(B^\circ\)。对范数误差 \(e^{-c h^{-4/3}}\lambda_0\) 可沿 \(n\) 次幂望远镜。各项把差取算子范数，另两步取 Hilbert–Schmidt 范数 \(\le e^P\lambda_0\)，其余归一范数至多 \(1+e^{-c h^{-4/3}}\)。对补压缩完全相同。此处 \(n\ge3\) 对充分小 \(h\) 自动成立。故截断误差除以 \(\lambda_0^n\) 仍至多 \(e^{-c' h^{-4/3}}\)。也可把归一改为截断物理首值 \(\ell\)，与 \(\lambda_0\) 的相对差同阶。

下层截断合格的表若在 \(\mathcal D\)，则在近中心规下逐边取到指定中心提升的最近逆像，可使上层边距等于下层边距。每个上层面的边距误差之和至多 \(4R\)，且投影距单位至多 \(h^{1/3}\)，故确在单位支的 \(h^{1/3}\) 球内。这份提升兼容。任意两份兼容提升之差是覆盖核中取值的平坦表，由顶点中心规变和三个中心缝组成，从而保持上层 \(\mathfrak d\)。反向投影不增距。因此对兼容块，(D39) 的酉映射也交织 \(1_\mathcal D,1_\mathcal O\)。未提升块全部在补空间，在 (E25) 的差中原样消去。上层不合格的磁端只有零算子。

于是只须对上层兼容块的
\(T=B^\circ/\ell\) 计算每个特征中 \(T^n-(1_\mathcal O T1_\mathcal O)^n\) 的迹。由 (D38)–(D40)，上层物理首值为一。用同一记号写拉回特征 \(\chi\)，记 \(T_\gamma\) 为物理 \(\gamma\) 扇区，\(\gamma=1,\chi\)。复共轭扇区等谱，故只需平凡减去指定扇区。按 (D37) 和 (D38)，这两个扇区的负值绝对值至多 \(e^{-c h^{-4/3}}\)，正表首对为 \(1,e^{-\delta_\chi}+O(e^{-c h^{-4/3}})\)。这里用未截断电核的正定性及磁乘子的双侧共轭，截断后不假设仍然半正定。

## 2　低能配对和稍大的圆

沿用 (D45) 的扇区正表 \(p_j,q_j\) 与 \(w_j=-\log\max(p_j,q_j)\)。有
\[
 |p_j-q_j|
   \le\exp\left[\frac{-\min_{i,J}(A_{i,J}-w_j T_i)
                         +P(h^{7/10}+w_j^{27/20})}{h}\right],
                         \qquad w_j\le 2w_* .                       \tag{E26}
\]
当 \(w_j\le h^{1/8}\)，这是 (D45) 证明中未合并各检测对的形式，上层单位支核在该证明适用范围内。井半径在这一步可随 \(j\) 选择。(D45) 的几何量只要求 (1019) 的两向可比和 (1020)，改用测地距不改变结论。

给出扩大窗需要的核对。对
\(h^{1/8}/2\le w\le 2w_*\)，用半径 \(R_w\asymp w^{9/10}\) 的共同井。对每个 \(i,J\)，按 [SLOPES (A7)–(A15)](../small-coulomb79/SLOPES.md) 在上层取跨根权，将开启半径取为 \(R_w\)，把根号内扣除的 \(p(u)\) 简化成常数
\[
                       p(u)=(w+h^{1/5})/Q_J .
\]
将每条同轴绕圈的类函数权取平均得 \(\varphi\)。有
\[
 \begin{split}
     \varphi(U^z)-\varphi(U^1)&= S_{i,J}-w T_i+O(Pw^{27/20}),\\
     \sup_{X\in\mathcal D_\epsilon}
            |\varphi(X)-\varphi(U^\epsilon)|&\le P R_w^{3/2},\\
 \left\|1_{\mathcal O} e^{\pm\varphi/h}T e^{\mp\varphi/h}
                             1_{\mathcal O}\right\|
                      &\le e^{-w-h^{1/5}/2}.
 \end{split}                                                       \tag{E27}
\]
这里井、补按当前半径，\(z_i=\exp(2\pi J)\)，其他轴任意。第一式在两端各删去 \(O(R_w)\) 的角后作一阶展开，余项至多
\(P(R_w^{3/2}+w\sqrt{R_w}+w^2/\sqrt{R_w}+h^{1/5})\)。因 \(h^{1/5}=o(w^{27/20})\) 得所称界。第二式见 [RETURN (A29)](../small-coulomb79/RETURN.md)。此处 \(\kappa=h^{2/3}V^{-1/3}=o(w^{27/20}/P)\)，故第一式也可用 \(A_{i,J}\)。

第三式只用 [OUTER (A18)–(A24)](../small-coulomb79/OUTER.md) 的行估计，不用半单地板。逐项说明如下。

* \(p=o(\Phi)\) 在距角端点 \(\ge R_w/4\) 上成立，因 \(w/R_w=O(w^{1/10})\)，(A7) 的一至五阶角导数界不增。用 (A15) 的同一平滑，(A19) 的梯度平方粗上端可去掉 \(P h^{2/3}\)，因为扣除常数总是正的。若最大伴随角 \(\rho<R_w/2\)，各近圈确在零斜率段，补空间迫使某轴有角代价至少 \(R_w/P\)。若 \(\rho\ge R_w/2\) 而内部根角 \(D\ge\rho/40\)，由 (A19) 的内部余量也至少得 \(R_w/P\)。两者均压过 \(w+h^{1/5}\) 及 (A22) 的小角与正则化损失。
* 其余 \(\rho\ge R_w/2,\ D<\rho/40\) 时，全部跨根角至少 \(R_w/4\)。由 (A20) 和 (A24)，对数上端为
\(-F_0-w-h^{1/5}+P(h^{73/100}+h^{97/100}/R_w)\)。这在整个区域成立，无需限制 \(\rho/h_0\) 或使用内管。电磁比较按 [CENSOR 第 1 节](../spatial-centre79/CENSOR.md)，近步的对数差 \(O_*(h^{49/25})\)，归一的对数费为 \(O_*(h^{2/3})\)。两种定向的远步和磁端尾在算子范数中都至多 \(\exp(P-c h^{-1/50})\)，用保留比例的原价吸收 \(P\operatorname{dist}(X,Y)/h\) 即可。上层只在单位支内使用同度量比较。两向共用正权的 Schur 检验给第三式。

由 (E27) 在实阈值 \(e^{-w_j}\) 作 (D48) 后的首返极小极大，即得 (E26)。在下文取 \(w\in[w_*,2w_*]\)，全部使用 **固定** \(R_w=R\) 和 (E24) 的井，不随所取圆改变补空间。也有
\[
              \|e^{\pm\varphi/h}T e^{\mp\varphi/h}\|_{\rm HS}\le e^P.
                                                                    \tag{E28}
\]
这是上层单位支上的逐点界，因电价能吸收 Lipschitz 倾斜，电归一和 \(\ell^{-1}\) 只带来 \(e^P\) 因子。

## 3　复圆与首返

选 \(t=e^{-w},\ w\in[w_*,2w_*]\)，使圆 \(|s|=t\) 到两扇区实谱的距离都至少 \(e^{-P}\)。确实绝对值超过 \(1/2\) 的谱点由二步迹计数至多 \(e^P\)，半径区间长至少 \(w_*/2\)。取较大的 \(P\) 并删掉这些半径的 \(e^{-P}\) 邻域即可。补块本身的范数小于 \(t\)，由 (E27) 的相似和自伴性得出。

写 \(A=T_{\mathcal D\mathcal D},\ B=T_{\mathcal D\mathcal O},\ C=T_{\mathcal O\mathcal O}\)，以及
\[
  N_s=(s-C)^{-1},\qquad R_s=A+B N_s B^*,\qquad
        R'_s=-B N_s^2 B^*,\qquad S_s=(s-R_s)^{-1}.
\]
在每个扇区内，\(S_s\) 是全预解式的井块。故 \(\|S_s\|\le e^P\)。\(N_s\) 及其用 (E27) 权作的两向共轭均有范数 \(\le P h^{-1/5}\)，因为 \(|s|=t\)，可直接用 Neumann 级数。没有把补空间的共轭核当成自伴。无权范数中 \(\|A\|_2,\|R_s\|_2,\|R_s-A\|_1,\|R'_s\|_1\le e^P\)，下标为 Schatten 指标。

在各井上乘相应中心特征的共轭值，将平凡井扇区酉识别到指定井扇区，方向沿用 [RETURN 第 2 节](../small-coulomb79/RETURN.md)。写 \(\Delta\) 表两扇区识别后的差。则
\[
 \|\Delta R_s\|_2+\|\Delta(R_s-A)\|_1+\|\Delta R'_s\|_1
     \le \mathcal E(w):=
       \exp\left[\frac{-\min_{i,J}(A_{i,J}-wT_i)
                                      +P w^{27/20}}{h}\right].    \tag{E29}
\]
确实先在全井空间取差，再压到物理平凡扇区。只有相对中心被检测的井对留下。每对选一条被检测轴，同时把起点井移到单位井。对 \(A\) 用 (E28)，对其余两项把权穿过两份边块及 \(N_s\) 或 \(N_s^2\)，边块各付一次 (E28)，由两个 Hilbert–Schmidt 因子给迹范数。即使中间的权不与中心投影对易，也只在全补空间上作这些估计，原来的 \(N_s\) 和 \(R_s\) 与规变、中心对易。最后按 (E27) 前两式撤去两端乘子，得到 (E29)，已把有限井数和 \(e^P\) 吸收。由预解式恒等式，\(\|\Delta S_s\|\le e^P\mathcal E(w)\)。

## 4　正则化后取迹

对每个扇区，用 \(\operatorname{Tr}_{\le t} T^n\) 表仅取绝对值不超过 \(t\) 的谱点。对 \(n\ge2\)，
\[
 \operatorname{Tr}_{\le t} T^n-\operatorname{Tr} C^n
    =\frac1{2\pi\mathrm i}\int_{|s|=t} s^n
       \operatorname{Tr}_{\mathcal D}
        \left[S_s-s^{-1}I_{\mathcal D}-s^{-2}A-S_s R'_s\right]ds .
                                                                    \tag{E30}
\]
为证此式，在全域中先用
\((s-T)^{-1}-s^{-1}I-s^{-2}T=s^{-2}(s-T)^{-1}T^2\)，补域对 \(C\) 同样处理。两边连续为迹类，可由谱定理逐点积分。乘 \(s^n\) 后删去的两项不贡献留数。按分块逆公式，补块预解式差为 \(N_s B^* S_s B N_s\)，循环迹即 \(-\operatorname{Tr} S_s R'_s\)。这给 (E30)。

不能单独取 \(S_s\) 的迹。按
\[
      S_s-s^{-1}I-s^{-2}A
               =s^{-2}(R_s-A)+s^{-2}S_s R_s^2
\]
处理井块，右边每一项的扇区差皆为迹类，迹范数至多 \(e^P\mathcal E(w)\)，由 (E29) 及两次 Hilbert–Schmidt 不等式得到。对 \(S_s R_s'\) 相同。故在两个扇区相减后，(E30) 的绝对值至多
\[
                         e^P e^{-nw}\mathcal E(w).                 \tag{E31}
\]

## 5　圆外低谱

在 (E26) 的窗内 \(P w_j^{7/20}=o(h^\tau/P)\)。对任一候选，若 \(T_i\le(1+h^\tau/2)T_{\rm req}\)，则
\(A_{i,J}+(nh-T_i)w_j\ge A_\chi+h^\tau T_{\rm req}w_j/2\)。
否则由 (D50) 得 \(S_i>(1+h^\tau/2)S\)，差额压过 \(P(\kappa+w_*)\)。因此 (E31) 至多为
\[
          \exp[(-A_\chi-h^{\tau+\alpha}/P)/h].
\]
圆外只有正值，按 (E26)，在两扇区中一对不可能只落到圆外一侧，因为 (E26) 的上端小于所选的谱距 \(e^{-P}\)。用
\(|p_j^n-q_j^n|\le n e^{-(n-1)w_j}|p_j-q_j|\)。
除首对外 \(w_j\ge c'\kappa\)，由 [SPECTRUM (19)](../spatial-well71/SPECTRUM.md) 及 (D37)–(D40)。故总和的绝对值至多
\[
            n\exp[(-A_\chi-\kappa h^\tau/P+P h^{7/10})/h].
\]
这里二步迹计数花费 \(P h\)，已吸收。首对差是
\(n\delta_\chi(1+O_D(h^D))\)，因
\(\delta_\chi=\exp[(-A_\chi+O_*(h^{7/10}))/h]\)，两向来源见 [LEVEL 第 3 节](../small-coulomb81/LEVEL.md)。各误差除它之后都超幂小，由 \(2/3+\tau<7/10\) 即知。平凡扇区迹除 \(\lambda_0^n\) 为 \(1+O_D(h^D)\)。这完成 (E25)。

该结论允许补迹大于 \(n\delta_\chi\)。在给定时间序列上，相对读数成立到所有固定幂的充要条件是正的补迹除 \(Z_0(B_h)\) 后为 \(n\delta_\chi\,O_D(h^D)\)。下游可以只对这份正迹使用有支架的作用比较。
