# 固定两份、真 \(m_A\) 上按流线逐胞分配

2026-12-17，ZR53–69。用 [ZR1–7](CURRENT.md) 的单份实符号 \(b=\sigma_A\)，并沿 [ZR17–28](RESERVE.md)、[ZR29–41](WEIGHT.md)、[ZR42–52](MARK.md)。\(U,Z\) 是从头到尾同两份独立平衡启动的原场，\(T\) 是固定同名、预定整色 (29)。本页的换元、流线和短时平滑只构造一只对偶试验。没有把胞位移、时间演化或替换场添进 \(T\)。

## 1　单份上的费用

令 \(M=V/256,\ c_l=l\sqrt M,\ |c_l|\le A_0 M\)。每条 ZR4 流线允许保留或丢弃，若保留则标记一个 \(l\)，在 \([0,1]\) 选绝对连续 \(p(t)\in\mathbb R^M\)、平方可积邻边流 \(J_t\)。要求
\[
 \sum_x p_x(t)=Y(X_t)-c_l,\quad
 B(t)=\dot p(t)/\sqrt m=a(W)(X_t)-\nabla_{\rm lat}^*J_t .
 \tag{ZR53}
\]
等式对时间几乎处处，选择可测。\(J_t\) 和 \(Jb\) 分别表示胞流和双份差。记 \(\nu\) 为 ZR50 中的固定单份函数，在下面指定常数选择顺序。对丢弃概率 \(\varepsilon\)，令
\[
 \mathcal C=1+ E_\rho\mathbf1_{\rm 保留}\int_0^1
                   e^{C_3|p(t)|^2}\big(\nu(X_t)+|J_t|^2\big)\,dt .
 \tag{ZR54}
\]
向量二范**不除胞数**。特别 \(\nu\ge1+|W|^2+|a|^2,\ E\nu\le C\)。因格差分算子范数固定，\(|B|^2\le C(|a|^2+|J|^2)\)。没有逐胞绝对值求和。

存在绝对正数 \(C,C_1,C_3,c\)，对一切上述选择和 \(m=m_A\)，有
\[
 \boxed{\quad
 \sqrt{\mathcal D_m(Jb)}\ \ge\
 c\,\frac{[Q-C_1\varepsilon-C\sqrt{p_b(1)}]_+}{\sqrt{\mathcal C}}
                    -Ce^{-cV}.
 \quad} \tag{ZR55}
\]
充分晚时取 \(\log m=o(V)\)。常数对所有符号和所有流线选择共同。\(C_1\) 可用 ZR7 的常数。尤其在正比例的有效符号上，若能丢弃至多 \(1/(64C_1)\) 的线使 ZR54 有统一上端，原**两份、真实 \(m_A\) 次**就有固定正损失。这里没有另加 \(\mathcal G_{\rm lay}\)、总作用端点、扩散路径带内或 \(m d_*\) 项。

## 2　零和位移先行，总量后补

写 \(\Pi_0 B=B-M^{-1}(\sum B)\mathbf1\)。令 \(r=\Pi_0p\)，\(\dot r=\sqrt m\,\Pi_0 B\)，\(z_l=(Y-c_l)/\sqrt M\)，故
\[
 p=r+z_l(X_t)\bar e,\qquad |p|^2=|r|^2+z_l(X_t)^2,\qquad
                         \bar e=M^{-1/2}\mathbf1 . \tag{ZR56}
\]
固定很小的 \(\alpha_1>0\)，使 ZR18–21 在 \(6\alpha_1\sqrt M\) 内的位移及合成都可用。取光滑截断 \(\theta(r)\) 在 \(|r|\le\alpha_1\sqrt M\) 为一、\(|r|\ge2\alpha_1\sqrt M\) 为零，梯度至多 \(C/\sqrt M\)。\(\tau_l=\tau(z_l/\sqrt M)\) 对 \(|z_l|\) 用同样阈值。大位移不作流的延拓。截断的误差将由 ZR54 同一费用支付。

以下 \(\int_l\) 表示在 \(U\) 处按 \(t\in[0,1]\) 积分，起点取 \(X_{-t}(U)\)，只计该起点被保留且标记 \(l\) 的轨道。所有轨道量在该时刻读取。取
\[
 \begin{aligned}
 \eta_l&=\int_l \xi\theta\,\phi_r,\qquad A_l=\eta_l W,\\
 d_{l,x}&=\int_l \xi\theta\,\phi_r (\Pi_0 B)_x,\\
 e_l&=\int_l \big[(\xi q-\xi')\theta-\xi\dot\theta\big]\phi_r .
 \end{aligned} \tag{ZR57}
\]
这里 \(\phi_r\) 是 ZR20 的密度，积分后的对象取值于 \(U,Z\) 双场。\(q,W\) 只在 \(U\) 处。令 \(\mathcal R_x=R_{\mathbf e_x}\) 用 ZR19。对任意光滑双份试验 \(w\)，
\[
 \int \left[\langle A_l,D_U w\rangle-\sum_x d_{l,x}\mathcal R_x w\right]
                        d\rho^2
        =m^{-1/2}\langle e_l,w\rangle .
 \tag{ZR58}
\]
确实沿一条线，微分 \(\int w(X_t,Z)\phi_{r(t)}(Z)d\rho(Z)\)，由 ZR20 得 \(\sqrt m\) 倍左端的方向。乘 \(j_t\xi(t)\theta(r(t))\) 后分部，\(\dot j_t=-qj_t\)，即为 ZR57。张量 \(d\) 满足 \(\sum_x d_{l,x}=0\)。未微分起点选择、最优 \(p\) 对场的依赖或 \(J_t\) 对场的依赖。

固定短时 \(s\) 见下。在 ZR58 的试验位置用 \(P_s\) 作用于 \(U\)，故 \(A_l'=P_s^{(1)}A_l,\ d_l'=P_s d_l,\ e_l'=P_s e_l\) 仍满足同式。\(P_s\) 和 \(\mathcal R_x\) 分属两份。再在新式的试验位置用 \(\tau_l w(U,\Phi_{-(Y-c_l)}Z)\)，\(\Phi\) 用 ZR19。设 \(\mathcal P_l\) 表示在 \(Z\) 上用这次逆向位移推前有符号密度。令
\[
 \begin{split}
 \widehat A_l&=\tau_l\mathcal P_l A_l',\qquad
 \widehat d_l=\tau_l\mathcal P_l d_l',\\
 V_l w&=\langle\widehat A_l,D_U w\rangle
           -\sum_x \widehat d_{l,x}\mathcal R_x w
           -\left(\sum_x a_x(\widehat A_l)\right)R w,\\
 G_l&=\tau_l\mathcal P_l e_l'
                   -\sqrt m\,\mathcal P_l (D\tau_l\cdot A_l').
 \end{split} \tag{ZR59}
\]
ZR19 给所有 \(\mathcal R_x\) 的推前不变。\(D_U\) 命中 \(\Phi\) 产生负号及**平滑后**的 \(a(\widehat A_l)\)。因而
\[
 \int V_l w\,d\rho^2=m^{-1/2}\langle G_l,w\rangle,\qquad
             V_l(Y(U)+Y(Z))=0 .
 \tag{ZR60}
\]
涉及流的试验可先在 \(Q_Z\) 的富余处光滑截断，ZR20 的支持及其所有导数上均取一。作用守恒是逐场等式。进入原各边投影还需第 4 节的分解。

## 3　抬升后的共同估计

对本页任何含密度的 \(P_s\) 或 \(P_s^{(1)}\) 项，\(\mathcal P_l\) 的效果是先在被积项中作
\[
 \phi_r(Z)\longmapsto\eta_\ell(Z)
   =\tau_2(\ell/\sqrt M)\phi_{r+\ell\bar e}(Z),\quad
 \text{在 \(U\) 上作用热流，最后才代 }\ell=z_l(U).
 \tag{ZR61}
\]
\(\tau_2\) 在 \(\tau\) 支撑为一，支撑稍大。这来自 \(\Phi_{-(Y-c_l)}\Lambda_{-r}=\Lambda_{-r-z_l\bar e}\)。给定输出 \(U\) 后，在热流的整个输入积分中所加的 \(\ell\) 相同。对有符号混合也可先作简单函数逼近。这里没有对输入 \(r\) 或 \(\ell=z_l(\text{输入})\) 求导。

下面核对三项上端。令 \(w_l^+=e^{z_l^2}\)，使用任意固定阶数 \(d\)。储备字 \(I\) 指长度至多 \(d\) 的任意指定字，\(R_*(Z)\) 表示任意具有固定统一 \(L^4\) 上端的储备乘子，可依赖行、字及格。允许固定倍的上端。
\[
 \begin{aligned}
 \left\|\sum_l G_l\right\|^2&\le C\mathcal C,\qquad
 \left\langle Jb,\sum_l G_l\right\rangle
       \ge Q-C_1\varepsilon-C\sqrt{p_b(1)}-Ce^{-cV}\sqrt{\mathcal C},\\
 \sum_{l,i}\sum_{r'\le d}\int w_l^+
    |R_{*,i}D_Z^{I(i)} D_U^{r'}\widehat A_{l,i}|^2\,d\rho^2
           &\le C\mathcal C .
 \end{aligned} \tag{ZR62}
\]
第二行 \(D_U^{r'}\) 可求全部指标，\(I(i)\) 每行可另选但不随被求和的 \(U\) 导数槽变化。允许把左边的任一被测分量再乘有界固定次、指定的局部力多项式，在下述证明末尾再加有限阶 \(d\)。

**参数代入。** 对 \(F(\ell)\) 用
\[
 \sup_\ell e^{-D\ell^2}|F(\ell)|^2
 \le C_D\int_{\mathbb R}e^{-D v^2/2}(|F(v)|^2+|F'(v)|^2)\,dv .
 \tag{ZR63}
\]
将 \(e^{-D\ell^2/2}F\) 作一维分部即得。先应用于 ZR61 输出的储备字和各阶 \(\partial_\ell^j\)。因 ZR21，\(D\) 可固定充分大，使输入端 \(\eta_\ell\) 的导数至所需阶在 \(e^{-D\ell^2/2}d\ell\,d\rho(Z)\) 的平方积分，连同指定的 \(R_*\)，上端 \(Ce^{C|r|^2}\)。乘子先用 Hölder，导数矩用 ZR21。给每个指定行或字单独使用同一上端。代入 \(z_l(U)\) 产生 \(e^{D z_l^2}\)。对 \(\tau_l,z_l\) 的正阶被测导数，在相关支撑上的全张量范数有界，因为 \(|f|\le C\sqrt M\)，高阶 \(D^jY\) 的全张量范数至多 \(C_j\sqrt M\)。由此只需在 \(\ell\) 代入之前估计各阶热流的平方积分，加 \(e^{(1+D)(y-l)^2}\) 和固定倍的指数余量。在 \(\tau_l\) 支撑 \(y-l=z_l\)，在热流输入端 \(r,\theta\) 可任意，但 \(0\le y\le Y/\sqrt M\) 且 \(|y-l|\le|z_l|\) 对所列 \(l\) 成立，取 \(\vartheta\) 非减且 \(\vartheta(z)\le z\)。

**导数与源项。** 对热流用 [ZR29](WEIGHT.md)，储备乘子视为给定。第二行逐输出 \(i\) 用 \(k_j=e^{-d(i,j)}\)，输入先积 \(Z,\ell\) 再对 \(i\) 求和，\(\sum_i k_j\le C\) 给
\[
 C\sum_l E_U\int_l e^{C(|r|^2+z_l^2)}|W|^2
       \le C\mathcal C. \tag{ZR64}
\]
各层换到起点用 ZR5。标量 \(G_l\) 同法，输入另有 \(|q|^2+1\) 及 \(|\dot\theta|^2\le Cm|B|^2/M\) 在 \(|r|\ge\alpha_1\sqrt M\)。\(D\tau_l\) 项只在输出 \(|z_l|\ge\alpha_1\sqrt M\)。在 ZR29 的指数预留一固定份，两个过渡项均多出 \(Ce^{-cM}\)，足以吸收 \(m\)。与 \(\theta\) 或 \(\tau_l\) 不等于一有关的源损失同理。更明确地，先估 \(\sum_l\int w_l^+|G_l|^2\)；对 \((1-\tau_l)P_s\int e_l d\rho_Z\) 在 \(y-l\) 权下估计，若 \(Y>(A_0+1)M\)，则 \(|y-l|\ge\sqrt M\)，故 \(1-\tau_l\) 支撑始终有同样指数余量。对 \(\theta\) 之外的原 ZR6 源只需起点一范，ZR54 直接付 \(Ce^{-cM}\)。层合并用 \(\sum_l e^{-z_l^2}\le C\)，截断 \(y-l\) 同样。若从 ZR54 直接作一范估计，则用 Cauchy 保留 \(\sqrt{\mathcal C}\)。

储备边只动时间边，ZR61 所有密度给空间读数同一个均值，故 \(\langle b(Z),G_l\rangle\) 等于这个均值乘 \(\langle1,G_l\rangle=0\)。第一份边缘除去上述截断损失即 \(\sum_l P_s q_l\)。ZR6 给 \(\|\sum q_l\|\le C\)，\(\|(P_s-I)b\|\le\sqrt{p_b(1)}\)。用 ZR7 即得 ZR62 第一行。

第二行的被测局部力用 [SH12](../physical-shell169/DUAL.md) 于 \(\sqrt{w_l^+}\) 乘相应系数。若权导数有 \(|z_l|\) 的固定幂，先在 ZR63 后另留一份输出指数。重复固定次即可。若只需字中指定的 \(U\) 导数，储备乘子可随该字改变，因每个末投影只有固定多个局部字。

## 4　把每一行接到真实的亏投影

本节证明对 SH5 的同一 \(G\) 和任意光滑 \(w\)，
\[
 \left|\int\sum_l V_l w\,d\rho^2\right|^2
                         \le C\mathcal C \langle w,Gw\rangle .
 \tag{ZR65}
\]
固定 \(l\)，暂去帽，写 \(A=\widehat A_l,\ d=\widehat d_l,\ a=a(A),\ \bar a=M^{-1}\sum a_x\)。用 ZR26 的 \(B_x\) 记局部速度，\(B^0\) 为均值。恒等分解为
\[
 \begin{split}
 V_l={}&\sum_i A_i(D_i-f_iB_{x(i)})\\
       &+\sum_x (a_x-d_x-\bar a)B_x
             +M\bar a(B^0-R)
             -\sum_x d_x(\mathcal R_x-B_x).
 \end{split} \tag{ZR66}
\]
第一行逐项保持真实作用和。第二行首项以 \(K_*(a-d)\) 改写为相邻 \(B_x-B_{x+\hat\nu}\) 的和。末项由 ZR26 在给定参数后逐项分解，未把 \(d_x\) 当作与储备场独立。

用 [RT27–30](../physical-return171/RETURN.md) 的末字规则，第一行用跨份原同名色，第二行全部取 [DK5–9](../physical-dirac170/DUAL.md) 的同一份内展开，故第二行的字**只对 \(Z\) 求导**。各末投影合并时对已求导的系数按层用 \(\sum_l e^{-z_l^2}\le C\)，所以只需按层收 \(w_l^+\) 倍平方。未将指数权移过投影。

* 第一行按 ZR62 即够。字分部后的局部储备乘子有统一四阶矩，按 ZR27 后的逆矩次序选固定邻域。所有需要的被测导数都在 ZR62 涵盖内。\(M\bar a(B^0-R)\) 用 RT25 的 \(N=1\) 版本，每个局部行从 \(Q_Z^{-1}\) 得 \(C/M\)，余下储备乘子同样有固定高矩。对 \(|\sum_i f_i A_i|^2\le C M\sum_i|f_i A_i|^2\)，每个输出行分别用 ZR62，\(O(M)\) 行和 \(M^{-2}\) 恰好抵消。储备字和储备乘子可随输出行取定。
* 末项给定 \(U\) 时，是 ZR61 中标量 \(P_s\) 和 \(\int_l\) 的正混合，每个参数给 \(\phi_{r+z_l\bar e}\) 乘确定的 \(\Pi_0 B\)。由 ZR27，在 \(U\) 处的末字费用平方根至多
\[
 C\mathbf1_{\operatorname{supp}\tau_l}\,e^{C z_l^2}
       P_s\!\left(\int_l e^{C|r|^2}|B|\right).
 \tag{ZR67}
\]
对其平方加权，用 ZR29、时间 Cauchy 及 ZR54。此处 \(P_s\) 输入的 \(z_l\) 由 \(p\) 支付，输出的 \(z_l\) 由 ZR29 先移到输入。没有在每个储备行先取最坏值再乘体积。
* 对 \(K_*(a-d)\) 还有一个需要消项的地方。按 ZR61，令 \(\eta_l(\ell)\) 表示 ZR57 中以 \(\eta_\ell\) 换 \(\phi_r\) 的标记。未代入 \(\ell=z_l\) 前，去掉共同 \(\tau_l\)，有
\[
 \begin{split}
 K_*(a-d)_{\rm 未代入}
 ={}&K_*\{a(P_s^{(1)}(W\eta_l(\ell)))-P_s(a(W)\eta_l(\ell))\}\\
    &+ P_s\int_l \xi\theta\,\eta_\ell K_*\nabla_{\rm lat}^* J_t .
 \end{split} \tag{ZR68}
\]
这里 \(K_*\) 杀死胞均值，\(K_*\nabla_{\rm lat}^*\) 是正交投影。第二行的每个末字只在 \(Z\) 中微分，ZR21 与投影收缩给 ZR67 同式，\(|B|\) 换为 \(|J_t|\)。第一行才使用 [ZR42、52](MARK.md)。对每一输出行的每种局部储备字和乘子用 ZR63。给定 \(U\)，所有行的输入 Hilbert 范数平方，即 \(R_{*,e}(Z)D_Z^{I(e)}\partial_\ell^j\eta_l(\ell)\) 在 \(e^{-D\ell^2/2}d\ell\,d\rho_Z\) 的二范平方，均由 \(C\int_l e^{C|r|^2}\) 控制。故 ZR52 给总费用上端
\[
          C\sum_l E_U \nu\,e^{C(y-l)^2}\int_l e^{C|r|^2}
                                    \le C\mathcal C .
 \tag{ZR69}
\]
由此证明 ZR65。若把 ZR68 的前两项分开，不能从 \(\nu\) 的一范上端得到这个结论。

**常数次序。** 先取 RT27、DK8 所需的固定邻域、字及矩数，再由 ZR21、63、67 定 \(D\) 和所有输出指数。以其中最大固定倍取 ZR42 的 \(C_0\)，并取 ZR29、42 都允许的同一短时 \(s\)。最后取 \(C_3\) 大于全部输入指数固定倍以吸收过渡带。所有常数对格数和 \(m\) 一致。对任意有限费用的选择，可先用截断的 \(B,J\) 或参数简单函数验证线性算子上端，再在相应二范下延拓；ZR58 的分部始终对原绝对连续的 \(p\) 作，不要求近似后的任意三个量仍满足 ZR53。

## 5　原时间结论

用 ZR60、62、65 将 \(\langle Jb,\sum G_l\rangle\) 拆为 \(Jb-w\) 与 \(w\) 两项。它的绝对值至多
\[
 C\sqrt{\mathcal C}\left(\|Jb-w\|+\sqrt{m\langle w,Gw\rangle}\right).
\]
[SH5](../physical-shell169/DUAL.md) 的下确界给 ZR55。所有投影有界，光滑稠密足以取极小值的极限。不需要双份总作用固定投影的描述，也没有在每只总作用壳上给一致谱隙。
