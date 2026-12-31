# 二次空间权的局域平移荷给出真实自旋二低质量窗下界

## 1　可以直接作用于十月原相和混合表的估计

沿用 [LIFT (5)](LIFT.md) 中的真实剪切 \(C\)、\(H(t)=t^6C(t)\) 和类时静止 \(T_{12}\) 自旋二谱 \(d\sigma\)。以下质量变量 \(s\) 为质量平方。固定任意 \(d>2\)、\(\epsilon>0\)。则存在与相、\(R\) 和试探质量 \(M\) 无关的有限 \(K\)，对 \(R\ge1,\ M>0\) 有
\[
 \boxed{\displaystyle
 H(dR)\ \le\ K R^{4+\epsilon}
       \left[R^2\sqrt{\sigma((0,M^2])}+e^{-RM}\right].}           \tag{56}
\]
对任意固定 \(N\ge10\) 还可用
\[
 \boxed{\displaystyle
 H(dR)^2\ \le\ K_N R^{12+2\epsilon}
      \int_{(0,\infty)}(1+R\sqrt s)^{-N}\,d\sigma(s).}             \tag{57}
\]
这里没有假设谱隙、谱密度存在或归一三点函数的大小。右边只看真实自旋二。左边也看得到迹和纵向光锥。相同公式用于原混合表，所有支撑相使用共同的常数。

例如令
\[
 M_R=\frac{(4+2\epsilon)\log R-\log H(dR)}R,\qquad
 l_R=R^{-6-2\epsilon} H(dR).
\]
由 [LIFT (6)](LIFT.md) 的共同上界，\(M_R>0\) 在充分大的 \(R\) 成立。取 \(M=M_R\) 并吸收 (56) 的末项，再用 \(\sigma((0,l_R])\le l_R^2\int_{(0,1]}s^{-2}d\sigma(s)\)，得到
\[
 \boxed{\displaystyle
   \sigma((l_R,M_R^2])\ \ge\ k R^{-12-2\epsilon} H(dR)^2}          \tag{58}
\]
对全部充分大的 \(R\) 成立，\(k>0\) 可与相无关。若无隙，则 \(M_R\to0\)，故任意晚的这些具体质量窗内都必须有谱。若有隙，\(M_R\to d m_D\)，于是也从实际张量场直接得到 \(m_2\le2 m_D\)，其中 \(m_2=\inf\{\sqrt s:s\in\operatorname{supp}\sigma\}\)。向全场传递仍采用[原局域荷和楔区论证](../../../../scalar/shear_gap_transfer.md)。

在 [LONGITUDINAL (54)](LONGITUDINAL.md) 的纵向极限情形，任意 \(\delta>0\)，所有充分小的 \(S>0\) 都有
\[
 \boxed{\displaystyle
   \sigma((S^{3+\delta},S))\ge S^{6+\delta},\qquad
   \int_{(S^{3+\delta},S)} s^{-2}d\sigma(s)\ge S^{4+\delta}.}       \tag{59}
\]
这是对每个相应读者的结论，没有把“充分小”宣称为逐相统一。特别 \(c>0\) 时适用。若无共同正隙且 [MASS (34)](MASS.md) 的方差上极限恰在临界值，也必须满足 (59)。故即使整个归一张量的长距二点都趋于纵向，真正的正质量自旋二仍不能在低端任意稀薄。

## 2　局域双旋度只读 \(d\sigma\)

以下在各相的 Minkowski 原场上工作，\(\eta=(+---)\)。写
\(B_{\mu\nu}=T_{\mu\nu}-\eta_{\mu\nu}\Theta/3\)，\(\Theta=\eta^{\mu\nu}T_{\mu\nu}\)。只用空间导数，取 \(i,j\in\{1,2,3\},\ j\ne i\)，定义
\[
 \mathcal R_{ji}=\partial_j^2 B_{ii}+\partial_i^2 B_{jj}
                  -2\partial_i\partial_j B_{ij}.
\]
每个 \(i\) 固定一个不同的 \(j(i)\)。对实、紧支撑、光滑、积分一的时间测试 \(f\) 与有足够大平台的空间截断 \(\chi\)，取
\[
       Q(f,\chi)=\tfrac12\sum_i
             \mathcal R_{j(i)i}\big(f(t)x_{j(i)}^2\chi(\mathbf x)\big).
                                                                    \tag{60}
\]
只要原 [Season、Reservation](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L11-L49) 的支撑几何适用，\(Q\) 对内部词的交换子恰等于 \(T_{00}(f\chi)\) 的交换子。事实上分部积分后，所有击中 \(\chi\) 的导数都在类空补。其余项中只有 \(\partial_j^2 x_j^2=2\) 留下，且 \(\sum_i B_{ii}=T_{00}\)。因此由 [原场词 Ward](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L53-L86) 和 [各相的 Force](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L50-L74)，有 \([Q,A]\Omega=\mathsf H A\Omega\)，至多差时间平移约定的统一符号。\(\mathsf H\) 是正能生成元。

[一阶旋度荷](../../../../scalar/stress_rest_channels.md)已消去了全部类时标量、非零光锥和真空常数。这里再取一次旋度，以改善低质量代价。令 \(\mathbf v=p_j e_i-p_i e_j\)。\(\mathcal R_{ji}\) 的符号是 \(-v_a v_b B_{ab}\)，\(\mathbf v\cdot\mathbf p=0\)。在标量和非零光锥上 \(B\) 的相应部分与 \(p_\mu p_\nu\) 成正比。在自旋二上 \(B=T\)，沿 \(\mathbf p\) 作 boost 不改变 \(\mathbf v\)。故用 [静止系投影](../../../../scalar/ward_audit.md)，该分量的真空自谱恰为
\[
            \tfrac43|\mathbf v|^4\,d\lambda_s(p)\,d\sigma(s).
                                                                    \tag{61}
\]
没有 \(1/s\) 的代价。所有导数都先对紧支撑测试定义。

## 3　固定几何与荷的上界

选 \(0<a<\min\{1/20,(d-2)/20\}\)。以 \(A_R\) 表示下节定义的局域实词，支撑在 \(|t|\le aR,\ |\mathbf x|\le aR\) 内。另取同节定义的固定局域词 \(B\)，原支撑在 \(|t|\le a,\ |\mathbf x|\le a\) 内。以 \(B_{\tau,\ell}\) 表示它移到 \((\tau,\ell,0,0)\) 后的词，取
\[
      \tau=aR,\qquad \ell=(2+10a)R .
\]
取 \(\chi_R(\mathbf x)=\chi_1(\mathbf x/R)\)，\(\chi_1=1\) 在半径 \(1+4a\) 球内，在半径 \(1+5a\) 球外为零。时间测试支撑在 \(|t|\le(1+a)R\)。于是与 \(A_R\) 的交集中，平台边缘至少隔 \((1+3a)R\) 的空间距离，最大时间差为 \((1+2a)R\)。与远词的整个支撑间至少隔 \((1+4a)R\) 的空间距离，最大时间差 \((1+3a)R\)。前者足以使用 Ward，后者使荷与远词交换。

取实光滑积分一的 \(\phi\)，支撑于 \((-a,a)\)。先令 \(f_R(t)=R^{-1}\phi(t/R)\)，再按[原整函数时间滤子](../../../../scalar/shear_gap_transfer.md)取
\[
  \widehat f_{R,M}(E)=\widehat\phi(RE)
          \frac{\cos(R\sqrt{E^2-M^2})}{\cosh(RM)}.
\]
在实轴上乘子不超过 1，且在 \(E\ge M\) 时绝对值至多 \(2e^{-RM}\)。偶次幂级数保证整性，\(|\Im\sqrt{z^2-M^2}|\le|\Im z|+M\) 保证指数型至多 \(R\)。与 \(\widehat\phi(Rz)\) 相乘后由 Paley–Wiener 得到所需实紧支撑测试，积分仍为一。这里保持 \(R,M\) 固定后应用一次 Ward。

写 \(Q_R=Q(f_R,\chi_R)\)，\(Q_{R,M}=Q(f_{R,M},\chi_R)\)。对任意 \(N\) 有
\[
 \begin{split}
 \|Q_R\Omega\|^2
   &\le C_N R^4\int(1+R\sqrt s)^{-N}\,d\sigma(s),\\
 \|Q_{R,M}\Omega\|
   &\le C\left[R^2\sqrt{\sigma((0,M^2])}+e^{-RM}\right].         \tag{62}
 \end{split}
\]
事实上 \(x_j^2\chi_R\) 的 Fourier 变换是 \(R^5\) 乘固定 Schwartz 函数在 \(R\mathbf p\) 的值。由 (61)，变元 \(\mathbf u=R\mathbf p,\ x=R\sqrt s\) 贡献的总幂为 \(R^{10-4-2}=R^4\)。无量纲壳积分中 \(|\mathbf u|^4/\sqrt{x^2+|\mathbf u|^2}\le|\mathbf u|^3\)，时间测试在 \(\sqrt{x^2+|\mathbf u|^2}\) 上迅速衰减，得到第一式。其右侧对 \(N\ge10\) 一致有界，因 \(s\le1\) 时 \(R^4(1+R\sqrt s)^{-N}\lesssim s^{-2}\)，高端由 [U3、U5](../../2026-12-12/physical-ward83/ULTRAVIOLET.md) 控制。分阈上、阈下应用乘子即得第二式。

## 4　近端时空平均和固定远端的高阶矩

取实非负、偶、光滑、积分一的单变量测试 \(f,g,h\)，均支撑在 \((-a/4,a/4)\)。令 \(g_R(u)=R^{-1}g(u/R)\)，并记 \(\widetilde T_{00}=T_{00}-\langle T_{00}\rangle_\xi\)，
\[
 B=\widetilde T_{00}(f\otimes h^{\otimes3}),\qquad
 A_R=\widetilde T_{00}\big((g_R*f)\otimes(g_R*h)^{\otimes3}\big).
\]
此处无指标的 \(B\) 仅指固定远端测试。各相分别中心化，平移微分与交换子不受该常数影响。近端是 \(B\) 的时空平移概率平均。此支撑满足上节要求。由 [能量密度的精确壳谱](../../../../scalar/ward_audit.md)，令
\[
       d\beta(s)=c\,\delta_0(ds)
                    +s^{-2}(\tfrac43 d\sigma(s)+\tfrac19d\rho(s)).
\]
记 \(B_N(R)=\int_{[0,\infty)}(1+R\sqrt s)^{-N}d\beta(s)\)，\(N\ge10\) 时逐相一致有界。则
\[
 \|A_R\Omega\|^2
   =\int d\beta(s)\!\int\frac{d^3p}{(2\pi)^3 2E}\,
         |\mathbf p|^4\,|\widehat f(E)\widehat g(RE)|^2
                  \prod_j |\widehat h(p_j)\widehat g(Rp_j)|^2
   \le C_N R^{-6} B_N(R).                                        \tag{63}
\]
用 \(E\ge|\mathbf p|\)，再用 \(\widehat g(RE)\) 吸收 \(B_N\) 的权。剩下的空间积分用 \(\widehat g(Rp_j)\) 缩放。这里选择 \(T_{00}\) 很重要，它没有固定正质量在静止时的非零常数项。

令 \(D=B_{\tau,\ell}\)。对每个固定 \(k\ge1\)，有 \(\sup_{\xi,R\ge1}\|D^k A_R\Omega\|<\infty\)。事实上近端平均的每一个平移词 \(B_y\) 都与 \(D\) 类空。故
\[
  \|D^k B_y\Omega\|^2
      =\langle D^{2k}\Omega,B_y^2\Omega\rangle
      \le \|B^{2k}\Omega\|\ \|B^2\Omega\|.
\]
右端只含固定测试的有限阶矩。由 [原逐词界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L184-L205) 和 [Completed.depends](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L60-L74)，包括中心化常数在内均逐相一致。再用三角不等式取平移概率平均即可。可直接在两份平均的范数平方中先对每对平移用 Cauchy–Schwarz，从而无需交换无界算子与向量积分。

实涂抹场在共同场词域上对称，故 \(\|D^j A_R\Omega\|\) 对 \(j\) 对数凸，这是相邻两阶之间的 Cauchy–Schwarz。于是对任意整数 \(k\ge2\)，(63) 给
\[
 \|D A_R\Omega\|
 \le\|A_R\Omega\|^{1-1/k}\|D^k A_R\Omega\|^{1/k}
 \le C_{k,N} R^{-3+3/k} B_N(R)^{(1-1/k)/2}.                     \tag{64}
\]
不需要较强的自伴延拓或不同区域之间的统计独立。

## 5　类空配对的时间导数有严格正号

记 \(D_R(\tau,\ell)=\langle B_{\tau,\ell}\Omega,A_R\Omega\rangle\)。在上述几何取值，有逐相一致的
\[
               |\partial_\tau D_R(\tau,\ell)|
                   \ \ge\ c_a R^{-7} H(dR) .                     \tag{65}
\]
先沿空间第一轴处理每个标量壳。固定横向动量 \(p_2,p_3\)，记 \(b^2=s+p_2^2+p_3^2\)。在类空 \(\ell>|\tau|\) 上
\[
 \int_{\mathbb R}\frac{e^{ip_1\ell-i\sqrt{b^2+p_1^2}\tau}}{2\sqrt{b^2+p_1^2}}dp_1
   =\int_{\mathbb R}\frac{e^{-\sqrt{b^2+u^2}\ell+u\tau}}{2\sqrt{b^2+u^2}}du .
\]
\(b>0\) 时可令 \(p_1=b\sinh v\)，将 rapidity 积分移至 \(v+i\pi/2\)，或先作实 boost 去掉 \(\tau\)，再由同一个余弦积分求得。移线时因 \(\ell>|\tau|\)，两端竖边的绝对积分趋零，原边按振荡积分理解。\(b=0\) 仅在横向零测集可能发生。变换对测试成立，可先限 \(b\) 离零再取极限。右边在相应支撑中有严格指数阻尼，低动量的 \(1/\sqrt{b^2+u^2}\) 对三维动量局部可积，(63) 的正测度在有界质量窗有限。因而所有下述微分、涂抹及极限均可在配对中完成。

原能量密度壳的 \(|\mathbf p|^4\) 在坐标中对应 \((-\Delta_{\mathbf x})^2\)。右侧这给恰好 \((s+u^2)^2\)。为使横向实轴因子全非负，预先将 \(g\) 选为偶的光滑非负概率密度与自身卷积，保留上面的支撑。对两个实偶测试涂抹后，令 \(E'=\sqrt{b^2+u^2}\)，得到
\[
 D_R=\int d\beta(s)\int\frac{du\,dp_2\,dp_3}{(2\pi)^3 2E'}
  (s+u^2)^2e^{-E'\ell+u\tau}
  \widehat f(iu)^2\widehat g(iRu)\,\widehat h(iE')^2\widehat g(iRE')
  \prod_{j=2,3}|\widehat h(p_j)|^2\widehat g(Rp_j).               \tag{66}
\]
用 \(u\) 的偶性，求 \(\tau\) 导数后指数的时间部分给 \(u\sinh(u\tau)\ge0\)。虚轴因子分别是偶实概率测试对 \(\cosh\) 的积分，均至少为 1。对 \(|Rp_2|,|Rp_3|\le c_1\) 取足够小的固定 \(c_1>0\)，其余 Fourier 因子也有固定正下界。再限 \(1\le Ru\le2\)，则
\[
 \partial_\tau D_R\ \ge\
     c_2R^{-7}\int e^{-(2+10a)R\sqrt s}\,d\beta(s).
\]
确实，缩放后三维体积给 \(R^{-3}\)，\((s+u^2)^2\) 给 \(R^{-4}\) 乘 \((R^2s+(Ru)^2)^2\)，这个多项式足以补偿 \(u/E'\) 在高质量的下降，且 \(\sinh(u\tau)\ge\sinh a\)。最后由 (5) 的有界角核，固定 \(x=R\sqrt s\) 时 \(H(dR)\) 每壳至多为常数乘 \(\int_{d\cdot x}^\infty y^5e^{-y}dy\)。因 \(d>2+10a\)，即得 (65)。

原 Ward 把 (65) 的导数绝对值写成
\[
 |\langle B_{\tau,\ell}\Omega,[Q,A_R]\Omega\rangle|
     \le 2\|Q\Omega\|\,\|B_{\tau,\ell} A_R\Omega\|.
\]
\(Q\) 可分别取 (62) 的两个荷。远端与近词、荷均类空分离，故只用交换性和实测试对称性。代入 (62)、(64)、(65)，令 \(3/k\le\epsilon\) 即为 (56)、(57)。保留 (64) 的全因子另得
\[
 H(dR)^2\le C_{k,N}R^{12+6/k} B_N(R)^{1-1/k}
                 \int_{(0,\infty)}(1+R\sqrt s)^{-N}d\sigma(s).
                                                                    \tag{67}
\]
各相上界常数一致。对相积分后用 Cauchy–Schwarz 及 \(x^{1-1/k}\) 的凹性，原混合表的相应 \(H,B_N,d\sigma\) 就满足同式。这一步只在两点和正标量谱上取混合，未把混合态当成唯一真空的纯态。

## 6　逆矩和低质量窗口的推论

若某个 \(\alpha>0\) 有 \(\int_{(0,1]}s^{-2-\alpha}d\sigma<\infty\)，取 \(N\) 足够大，(57) 右侧为 \(O_\epsilon(R^{8+2\epsilon-2\alpha})\)。若 \(\alpha>4\)，则必有 \(c=0\)。此时还有更强的
\[
 \boxed{\displaystyle
     \int_{(0,1]}s^{-2-b}(d\sigma+d\rho)<\infty
                  \quad\text{对每个 }0\le b<\alpha-4.}           \tag{68}
\]
确实，从已知的 \(b=0\) 开始。若已有某个 \(b\) 的有限性，便有 \(B_N(R)\lesssim R^{-2b}\)，其中 \(N\) 可以增大。由 (67)，
\(H(dR)\lesssim R^{4-\alpha-b+(3+b)/k}\)。
令 \(k\) 足够大，因 \(W\le C\)，再用 [LONGITUDINAL §1](LONGITUDINAL.md) 中的逆向积分，即可取得所有 \(b'<(\alpha+b-4)/2\) 的有限性。迭代给出 (68)。在无隙且自旋二全部负幂矩有限时，[LONGITUDINAL (52)](LONGITUDINAL.md) 迫使 \(\limsup\mathcal V=\infty\)。

最后证明 (59)。若 \(H\) 正慢变，则 \(\log H(dR)=o(\log R)\)。例如在二倍列上对相邻对数增量取算术平均，其间用 \(C\) 递减及 \(H=t^6C\) 控制。故 (58) 的 \(M_R=O(\log R/R)\)，\(l_R=R^{-6-2\epsilon+o(1)}\)，而右侧为 \(R^{-12-2\epsilon+o(1)}\)。给定 \(\delta>0\)，取足够小的常数 \(\epsilon,b>0\)，使
\[
 (6+2\epsilon)(1/2+b)<3+\delta,\qquad
 (12+2\epsilon)(1/2+b)<6+\delta .
\]
令 \(R=S^{-1/2-b}\)。充分小的 \(S\) 上有 \(M_R^2<S,\ l_R>S^{3+\delta}\)，且 (58) 右侧大于 \(S^{6+\delta}\)，即得 (59)。

(56)–(59) 涉及的是十月真实场而非独立的二点正谱模型。其下界仍允许质量一直延伸到零。尚未从中排除全部满足这些必要条件的实际无隙行为。

