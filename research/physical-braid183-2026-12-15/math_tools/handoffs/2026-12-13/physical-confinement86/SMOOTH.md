# 连通紧单群的带电底能没有正的裸面积系数

取紧连通单群、原忠实酉表示和真实各向同性 Wilson 转移。给任一有限中心子群及其非平凡三轴电角色 \(\chi\)。沿固定正物理空间三边趋近的十月裸格，用 [AREA](AREA.md) 的 \(D_\chi\) 及 \(\varepsilon_\chi=aE_\chi^{\rm phys}\)，有
\[
 \boxed{\qquad
    \varepsilon_\chi\ge
        \exp[-C_{\bf L}\sqrt{\beta_N}\,D_\chi],\qquad
       \lim_{N\to\infty}
            \frac{-\log(aE_\chi^{\rm phys})}{\beta_N D_\chi}=0 .
       \qquad}                                                     \tag{62}
\]
这里 \(C_{\bf L}\) 可由同空间一次普通热迹控制，下文给出具体依赖。与 [AREA (58)](AREA.md) 的真实非连通紧单群相比，在 \(\beta_N D_\chi\) 尺度上得到严格不同的答案。该下端仍随细化趋零，没有给支撑相的正物理率。证明不使用相关正号或中心通量按空间面积衰减的假设。

## 1　一个改动端点的保 Haar 变换

选检测到该角色且横面积 \(A_0=D_\chi\) 的空间方向 \(i\)，取 \(h\in Z(G)\) 使 \(\chi_i(h)\ne1\)。令 \(R\) 是该方向所有末缝边乘 \(h\) 的变换。设
\[
      m=\lfloor\beta^{1/3}\rfloor,\quad w=m,\quad
      l=\lfloor\sqrt m\rfloor,
      \qquad n_j\ge 2m+5\quad(j=1,2,3).
\]
先固定前后片及长度 \(l\) 的一步权乘积，含每端一半磁面。对始片 \(U^0\) 按 [FRAME (59)](FRAME.md) 取附加高斯数及 \(X_x^0\)，沿原时间边 \(P_r(x)\) 传播
\[
               X_x^{r+1}=\operatorname{Ad}_{P_r(x)^{-1}}X_x^r
                          \qquad(0\le r<l).
\]
在第 \(i\) 个坐标的最后 \(w\) 段非跨缝边上，令实函数 \(\phi_x\) 从 0 逐格增加 \(1/w\) 到 1，在跨缝处回到 0，之前为 0。对任一正向空间边 \(xy\)，写 \(p_{xy}=1\) 表示它是该 \(i\) 末缝的边，其他为零。于是
\[
       d_{xy}=p_{xy}+\phi_y-\phi_x
\]
只在那 \(w\) 段上为 \(1/w\)，其余为零。置 \(v_r=r/l\)。对内片 \(1\le r<l\)，作
\[
 (U^r_{xy})'=
 e^{v_r(p_{xy}-\phi_x)X_x^r}\ U^r_{xy}\ e^{v_r\phi_y X_y^r}.
                                                                    \tag{63}
\]
初片不动。末片只作 \(U^l\mapsto R U^l\)。时间边只改最后一步，
\[
                 P_{l-1}(x)'= e^{-\phi_x X_x^{l-1}} P_{l-1}(x).
\]
这是从原端点到新端点的双射。固定高斯数和始片，所有 \(X^r,\ r<l\) 只依赖未改的前 \(l-1\) 层时间边。因此其余变量只是逐边左右乘，给条件 Haar 精确等价。末片平坦中心平移不改变磁面，末步补的左乘恰使识别到前片的末边与 (63) 在 \(v_l=1\) 的公式相同。无需给时间边选规，也没有对初片光滑性作假设。

## 2　期望代价

以 \(d(U,V)=q(UV^{-1})\) 为双不变弦距。下面只在无扭曲的原时间圆上估算，长度 \(n\ge\max(2l,\log\beta,3)\)。对每条空间边，按 (59) 与同边上宽 1、长 \(r\) 的时间长方环 (60)，有
\[
       \mathbf E|X_x^r-\operatorname{Ad}_{U^r_{xy}}X_y^r|^2
              \le C\eta,\qquad \eta=m^{-2}+(m+l)/\beta .           \tag{64}
\]
确实，把两项平行搬回初片，边路之差正是长方环，且 \(X\) 有界。这里不用 \(X\) 与环独立。

空间磁面中 (63) 的 \(\phi\) 因子组成整片规变，在面价中抵消。只剩末缝上左乘 \(e^{v_r X_x^r}\)。有变化的面是 \(i\) 末缝与横向 \(j\) 的交叉面。将两个乘子沿源侧 \(j\) 边平行比较，面弦长的变化绝对值至多
\(C|X_x^r-\operatorname{Ad}_{U_{xy}^r}X_y^r|\)，其中 \(xy\) 是该 \(j\) 边。每片至多 \(2A_0\) 个这种面。

对时间电面，将后片边搬回前片，写 \(B=P_r(x)U^{r+1}_{xy}P_r(y)^{-1}\)。原弦长是 \(d(U^r_{xy},B)\)，变换后为
\(d(F_{v_r}(U^r_{xy}), F_{v_{r+1}}(B))\)，其中
\[
                 F_v(B)=e^{v(p_{xy}-\phi_x)X_x^r} B e^{v\phi_y X_y^r}.
\]
末步的形式已由第一节保证。固定 \(v\) 时这个变换等距。对 \(v\) 微分再用双不变性，面弦长变化至多
\[
       C l^{-1}
         \left(|d_{xy}|+
            |\phi_y|\,|X_x^r-\operatorname{Ad}_B X_y^r|\right).
\]
第二项的协变差就是后片的 (64)。每层有
\(\sum_{xy} d_{xy}^2=A_0/w\)，可能改动的边数至多 \(C A_0 w\)。

弦长增加至多 \(D\) 时，面价增加至多 \(qD+D^2/2\le s+D^2\)。令 \(\Delta\) 为该段全部作用含 \(\beta\) 的新值减原值。由第一节单面估计及上述计数，
\[
 \begin{split}
  \mathbf E(\Delta)_+
   &\le C\beta A_0
        \left[l(\eta+\beta^{-1})+\frac{wl}{\beta}
                         +\frac1{wl}+\frac{w\eta}{l}\right]\\
   &\le C_0\sqrt\beta\, A_0 .                                     \tag{65}
 \end{split}
\]
这个估计只计一份长度 \(l\) 的段。若不在时间中连续改变空间片上的规变，末端协变误差就需在一步集中支付，得不到这里的 \(w\eta/l\)。

## 3　正权重叠迫使一条角色收缩

以 \(T\) 记原转移，\(P=T^l\)。设 \(B_*\) 是 \(P\) 的积分核中只保留 \(\Delta>N\) 的部分，附加高斯数也取平均。记 \(G_*=P-B_*\)。第一节的保 Haar 变换给逐点核不等式
\[
                         P(X,RY)\ge e^{-N}G_*(X,Y).               \tag{66}
\]
两片端点均为原群空间场。固定 \(X\) 和随机数，变换后的好路径只占目标路径积分的一部分，故不需要逆变换后的事件也好。

令 \(q_0\) 为 \(h\) 的阶，\(\Pi\) 为 \(R\) 生成循环群的平凡投影，\(\Pi_\omega\) 为给定角色在此子群上的投影，非平凡值为 \(\omega\)。对 \(a,b\ge0\)，
\[
        |a+\omega b|\le a+b-(2-|1+\omega|)\min(a,b).
\]
将 \(\sum_j\overline\omega^j P(X,R^jY)\) 每两相邻项配对，循环求和并除以二。由 (66)，相邻两个核的较小值至少 \(e^{-N}G_*(X,R^jY)\)。于是
\[
        |P\Pi_\omega|\ \le\
       (1-\rho)P\Pi+\rho B_*\Pi,\qquad
       \rho=(1-|1+\omega|/2)e^{-N}.                               \tag{67}
\]
这是逐点核的绝对值。写 \(n=Ml\) 为偶数，\(M\ge2\)。沿 \(M\) 个段组成的闭链展开右边。以 \(P\Pi=(G_*+B_*)\Pi\) 为正积分，若至少半数段标为好，折扣至多 \(e^{-\rho M/2}\)。若好段少于一半，坏段比例的两倍至少一，按循环对称只需一段的坏权。故
\[
  \operatorname{Tr}(\Pi_\omega T^n)
       \le e^{-\rho M/2} Z(n)+2\operatorname{Tr}B_* T^{n-l}\Pi .
\]
为只用无扭曲的 (65)，用 Hilbert–Schmidt Cauchy，
\[
 \begin{split}
 |\operatorname{Tr}B_* T^{n-l}\Pi|^2
    &\le \operatorname{Tr}(B_* T^{n-2l} B_*^*)\,
                     \operatorname{Tr}(\Pi T^n)
       \le\operatorname{Tr}(B_* T^{n-l})\,Z(n).
 \end{split}
\]
最后用 \(B_*^*\le P\) 的逐点非负核比较，\(n=2l\) 时直接按内积。第一因子除以 \(Z(n)\) 是普通律的一段坏概率。由 Markov 不等式，
\[
      \frac{\operatorname{Tr}(\Pi_\omega T^n)}{Z(n)}
       \le e^{-\rho M/2}
                    +2\sqrt{C_0\sqrt\beta\,A_0/N}.               \tag{68}
\]
未将各段错误当作独立，亦未对单独扭曲律作期望估算。

## 4　同一空间的短热预算与物理指数

任选 \(n_0\ge3\)，取 \(C_*\ge Z(n_0)/\lambda^{n_0}\)。例如可取
\(C_*= Z(n_0)^2/Z(2n_0)\)，只用该空间两只普通圆。
令
\[
            N=256 C_0 C_*^2\sqrt\beta\,A_0 .
\]
取不小于 \(2\rho^{-1}\log(4C_*)\) 的最小偶数 \(M\)，并同时要求 \(Ml\ge n_0,\log\beta,3\)。由 (68) 及真空归一热量非增，
\[
    (\lambda_\chi/\lambda)^{Ml}
        \le \lambda^{-Ml}\operatorname{Tr}(\Pi_\omega T^{Ml})
        \le 3/8,\qquad
                  \varepsilon_\chi\ge\frac{\log2}{Ml}.             \tag{69}
\]
这里 \(\chi\) 的三轴块属于所取循环角色块。若只要有限格结果，(69) 已可单独使用。取 \(n_0\) 在任一固定正物理时间附近，按[原热量矩形上端](../../2026-12-12/physical-density84/RECTANGLE.md)及[共同形状](../../2026-12-12/physical-audit84/SCALES.md)，\(C_*\) 在固定正空间紧集上有共同上端。\(D_\chi\asymp a^{-2}\)，\(\beta_N\asymp\log(1/a)\)，故 (69) 得到 (62) 第一个不等式。

为核查 (62) 的极限另一边，只需 \(\varepsilon_\chi\le C\beta V_s\)。固定每个指定的中心角色，原忠实表示及其对偶的有限次张量中有某个不可约分量带该角色。因为原不可约分量的中心角色共同分离有限中心子群的点，它们生成全部对偶群，取相应张量即可。沿各空间基圆取这些表示的迹并相乘，得非零规变不变函数 \(f\) 属于所需角色，各基圆不共用边。逐边电卷积在每个所需分量上的本征值至少 \(e^{-C\beta}\)。直接展开
\(e^{-\beta}e^{\beta(\operatorname{Tr}v+\overline{\operatorname{Tr}v})/(2r)}\)，在非负角色系数中保留指定张量幂，再除表示维数即可。空边同样有此下端。普通磁半乘子 \(D\ge e^{-3\beta V_s}\)，取 \(D^{-1}f\) 试验，得到 \(\lambda_\chi\ge e^{-C\beta V_s}\)。又 \(\lambda\le1\)，于是
\(-\log\varepsilon_\chi\ge-\log(C\beta V_s)=o(\beta D_\chi)\)。结合第一边即得 (62)。

严格说 (62) 只排除了在**裸** \(\beta_N D_\chi\) 主尺度上的正面积系数。它既不排除固定 \(\beta\) 下的物理面积律，也没有证明任一非平凡电荷的物理底能有正下极限。对于中心平凡的连通群这项带电结论为空。
