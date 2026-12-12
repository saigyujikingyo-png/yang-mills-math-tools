# 镜像力、单一辅助尺度与真实源的范围

沿用 [CENTER](CENTER.md) 的 \(L,P_t,Q_t,\nu_{a,t}\)。本稿中 \(Q\le Ca\)，并令 \(0<t\le1\)。所有 \(C\) 不依赖体积、截止、方向选择。只有第 3 节用两臂等长。给出单一辅助尺度
\[
                      t_\beta=\beta^{-1/5}.                         \tag{8}
\]
对 \(g=P_{t_\beta}f\) 有 \(\|f-g\|_2^2\le\beta^{-1/5}Q=o(a)\)，\(Q_{t_\beta}\le Q\)。任意共同弱极限 \(\nu_a\to\nu,\ \nu_{a,t_\beta}\to\nu_*\) 均满足 \(\nu_*\le\nu\) 和全驻点。等长时有镜像结论 (3)。先取固定 \(t\) 的极限再令 \(t\downarrow0\) 也成立。

## 1　局部梯度的传递

记 \(D\) 在此节为全部边三个单位纯虚四元数左旋导数构成的列，三分量合并作 \(D_e\)。[CENTER](CENTER.md) 中的标量预测损失在需要时写 \(D_{\rm pred}\)。各左旋导数与球面 Laplace 对易。对 \(D P_t f\) 的方程为
\[
         \partial_t D P_t f=-(L\,{\rm Id}+B)D P_t f .
\]
\(B\) 是乘法矩阵，由 \(D_eD_k S\) 和同边旋转的 Lie 括号乘 \(D_k S\) 构成。每块范数逐点由非负常数矩阵 \(B^0_{ek}\) 控制，行列和皆有共同上界 \(C_0\)。由 Duhamel 迭代和标量半群正性，
\[
   |D_e P_t f|\le\sum_k (e^{tB^0})_{ek}P_t|D_k f|,
   \qquad
   q_{e,t}\le e^{C_0t}\sum_k(e^{tB^0})_{ek}P_t q_k .                  \tag{9}
\]
第二式用 Jensen。另在全场二范数中有
\[
     \|D P_t f-P_t D f\|_2\le C_0t\|Df\|_2,                           \tag{10}
\]
因为 \(\|D P_s f\|_2^2=\beta Q_s\le\beta Q\)，且 \(P_t\) 为收缩。

若 \(b_e=b\circ\tau_e\) 是统一光滑局部测试，则 \(\sup_e\|Lb_e\|_\infty\le C_b\)。由 (10)、Jensen、可逆性，非负 \(b\) 有
\[
           \nu_{a,t}(b)\le\nu_a(b)+C_b t Q/a .                      \tag{11}
\]
具体地，以 \(P_tD f\) 代替 \(D P_t f\) 后，主项至多 \(a^{-1}E\sum_e(P_t b_e)q_e\)。这就给出 \(\nu_*\le\nu\)，所以 [CENTER (6)](CENTER.md) 的完整半臂极小性传给 \(\nu_*\)。

再有局部配对公式
\[
 \left|\nu_{a,t}(b)-
        \frac1{a\beta}\operatorname{Re}E
         \sum_e b_e\langle D_e f,D_e P_{2t}f\rangle\right|
         \le C_b(t+\sqrt{t/\beta})Q/a .                             \tag{12}
\]
这里 \(b\) 实值。为证此式先按 (10) 换成 \(P_t D f\)，然后在标量半群中移动乘子 \(b_e\)，最后用 (10) 换回 \(D P_{2t}f\)。对易误差的二范数由
\[
 |P_t(b_e v)-b_e P_t v|^2
           \le E_{\omega}|b_e(\omega_t)-b_e(\omega)|^2\, P_t|v|^2
           \le C_b(t^2+t/\beta)P_t|v|^2
\]
控制。第二步由局部 \(Lb_e\) 和 \(\nabla_X b_e\) 的一致上界及热流鞅的二次变差给出。对各边平方求和只付输入向量的总二范数。此论证未假定左旋导数组成的矩阵半群本身自伴。

## 2　随截止一起减小的热流时间

用 \(Q_s\le Q\) 重新计算 [CENTER 第 4 节](CENTER.md) 的界，中心 Hessian 平方和至多 \(C\beta^2 Q/t\)，混合 Hessian 平方和至多 \(C\beta^2 t Q\)。于是对每个固定相对链接位置 \(\ell(e)\)，
\[
             E\sum_e q_{e,t}|\nabla_{\ell(e)}S|^2
                         \le C Q/(\beta t).                          \tag{13}
\]
联合 \(t\to0,\ \beta t\to\infty\) 时，(11) 和 (13) 已给出完整作用上端、两臂最小性、全驻点。取 (8) 时 (13) 余项为 \(O(\beta^{-4/5})Q\)。

## 3　排除两个不同的中心切向力

本节要求在每个原热圆上，两张中心片恰好隔半个周期。取根附近任一固定的中心空间边 \(p=p(e)\)，任一单位纯虚四元数 \(l\)。记
\[
 \begin{split}
  y&=\langle lX_p,Y_p\rangle,\qquad z=\langle lX_p,Z_p\rangle,\\
  m_p(X)&=E[y\mid X],\qquad
  \Gamma_p(X)=E[(y-m_p)^2\mid X],\qquad b_e=(y-z)^2.
 \end{split}
\]
由条件独立和等长反射，\(E[b_e\mid X]=2\Gamma_p\)。由 (1) 连同 \(D_{p,l}y=-\langle X_p,Y_p\rangle\)，
\[
         \beta\Gamma_p=D_{p,l}m_p+E[\langle X_p,Y_p\rangle\mid X] .
\]
即使 \(m_p\) 依赖整片，仍有**逐配置上端**
\[
                         P_t\Gamma_p\le C(\beta t)^{-1/2}.           \tag{14}
\]
事实上 \(m_p\) 的上确界至多一。由 [CENTER 第 4 节](CENTER.md) 的反向梯度界，\(\|D P_s m_p\|_\infty\le C\sqrt{\beta/s}\)，这里取整个向量的欧氏长度。再用 (10) 的 Duhamel 原式，逐分量有
\[
      \|P_tD_{p,l}m_p-D_{p,l}P_t m_p\|_\infty
                      \le C\int_0^t\sqrt{\beta/s}\,ds .
\]
因 \(0<t\le1,\ \beta\ge1\)，这就证明 (14)。由 (9)、可逆性和列和上界，
\[
            E\sum_e q_{e,2t}\Gamma_{p(e)}
                          \le C(\beta t)^{-1/2} Q.                  \tag{15}
\]
常数延拓到 \(2t\le2\) 只需一个固定因子。

现在用 (12)。对其中交叉项按 \(\sqrt{b_e/\Gamma_p}\) 与 \(\sqrt{b_e\Gamma_p}\) 分拆，\(\Gamma_p=0\) 时可先加正则再取极限。由于原 \(q_e\) 只读 \(X\) 而 \(0\le b_e\le4\)，有
\[
 \begin{split}
  \frac1\beta E\sum_e b_e |D_e f|\,|D_eP_{2t} f|
  &\le \Big(E\sum_e q_e b_e/\Gamma_p\Big)^{1/2}
        \Big(E\sum_e q_{e,2t} b_e\Gamma_p\Big)^{1/2}\\
  &\le C Q(\beta t)^{-1/4}.
 \end{split}
\]
因此
\[
          \nu_{a,t}(b)\le C (Q/a)
                  \left[t+\sqrt{t/\beta}+(\beta t)^{-1/4}\right].    \tag{16}
\]
取 (8) 为 \(O(\beta^{-1/5})Q/a\)。取三个正交 \(l\)，再遍历所有中心边，就得到 (3)。原梯度和热流后梯度的交叉配对很重要，\(q_{e,t}\) 已依赖两臂，不能对它直接使用条件平均 \(E[b_e\mid X]\)。

由中心片全驻点方程和 (3)，
\[
               \nabla M_{\rm sp}(X)=2\Pi_X Y=2\Pi_X Z .
\]
在时间规下把任一臂作站点镜像，每个非中心片的驻点方程由原式及反射得到，中心片的方程正是此式。由 [CENTER (6)](CENTER.md) 仍有相同作用和半臂最小性。若原极限非平坦，则中心片有非零空间曲率，镜像后也非平坦。因此排除这类反射驻点足以排除 \(\nu_*\) 中的非平坦部分。尚未得出原有两臂逐链接相同，也未断言 \(\nu_*\) 的非平坦部分一定有正质量。

## 4　保留原费用的精确条件

记 \(\sigma_a\) 为 \(L\) 在 \(f\) 上的正谱测度，零频不影响后式。有
\[
    \nu_a(1)-\nu_{a,t}(1)
          =\frac1a\int \lambda(1-e^{-2t\lambda})\,d\sigma_a(\lambda).
                                                                         \tag{17}
\]
因此若
\[
          \lim_{\epsilon\downarrow0}\limsup_{a\downarrow0}
                \frac1a\int_{\lambda>\epsilon\beta}
                           \lambda\,d\sigma_a(\lambda)=0,             \tag{18}
\]
可按对角选择 \(t\downarrow0,\ \beta t\to\infty\) 使 (17) 趋零。具体地先令 \(\epsilon_k\downarrow0\) 使上端小于 \(1/k\)，再按细化分段取 \(t=1/(\beta\sqrt{\epsilon_k})\)，使 \(\beta\sqrt{\epsilon_k}\to\infty\)。低频段的损失至多 \(2\sqrt{\epsilon_k}Q/a\)。在此条件下 \(\nu_*=\nu\)，完整原梯度也得到上述镜像结论。更简单的充分条件是 \(\|Lf\|_2^2=o(\beta a)\)。式 (18) 涉及冻结原臂后的条件热流，和物理哈密顿量的谱是不同对象。

反向地，若存在上述联合尺度令 (17) 趋零，则对每个固定 \(\epsilon>0\)，(17) 在 \(\lambda>\epsilon\beta\) 上的因子趋一，故 (18) 必成立。这样区分了保留原费用与仅保留读数。即使没有 (18)，(4) 仍给 \(g_{t_\beta}\) 与真实 \(f\) 相差 \(o(\sqrt a)\)，同一线性族不增加中心梯度费，所有一阶归一误差得到明确界。由 \(Q=O(a)\) 单独推不出 (18) 的谱紧性。

## 5　真实源和几何次序

若按 [NECESSITY 第 1、3 节](../seam-order/NECESSITY.md) 的扩张对
\[
 X_j=(X(-ja),X(R/2-2A+ja)),\qquad 0\le j\le n=A/a,
\]
则仅 \(j=n\) 是严格等长中心。\(j\ge1\) 时 \(s=f_{j-1}\)，\(D_{\rm pred}=\|f_{j-1}\|_2^2-\|f_j\|_2^2\)，是真源的逐步预测损失。一般 \(j\) 可用 [CENTER 第 4 节](CENTER.md) 及本稿第 1–2 节。第 3 节所需的两臂 iid 只在 \(j=n\) 直接具备。多数层 \(D_{\rm pred}=O(a)\) 的结论不能指定到 \(j=n\)，也不能自动改为多数层 \(Q=O(a)\)。

另一种同一热圆的真源摆放方式是让
\[
     \widetilde X_j=(X(-ja),X(R/2-ja)),\qquad 0\le j\le A/a .
\]
选 \(R>16(A+1)\)，源在原来的固定正时间小盒，\(a\) 足够小时与两片及入射电面分离。此时每对中心片均等长，且
\[
     \|\widetilde f_j(v)\|_2^2=v^*Q_{2ja}v
\]
为同一个真实反射配对，反射正性与 [NECESSITY (6)–(7)](../seam-order/NECESSITY.md) 所用的有界源和空间平移表可原样保留。在间距小于 4 的区间可由半周期内的反射凸性及继续平移到更大分离时刻的统一上界来估计，也可只选 \(ja\ge2\)。后者直接有 \(v^*Q_{2ja}v\ge c e^{-2gA}|v|^2\)。于是只要在这些向量上得到 \(Q=O(a)\)，平滑前后真实源的非零配对、维数和上确界均保留。中心梯度总费用按 (4) 逐向量不增，支撑只额外读取两束紧邻电面。若加入 [NECESSITY (2)](../seam-order/NECESSITY.md) 的局部小盒限制，仍用与同一个远源的配对及 \(L^\infty,L^1\) 对偶。

此时向内各收一层的相邻片为 \((X(-ja+a),X(R/2-ja-a))\)，不同于 \(\widetilde X_{j-1}\)。所以这里的 \(D_{\rm pred}\) 不再是这些等长配对的逐步差。上述几何没有额外复制一次内弧来替换原外弧，也未把等长结论用于非等长切口。
