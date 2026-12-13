# 两倍时距的必要性及一个适用于原场的检验

在 [RANK](RANK.md) 的反向中，如果目标是以非负混合生成两片，
对于一般正转移不能把两倍改成任何更小的固定倍数而保持相同的秩幂。
下面允许有误差的混合，其各项可以不对称。所有对数为自然对数。
这与共同信息和信道合成有关。这里逐项处理相关系数趋零的极限，
不把固定信道的大样本渐近式直接用到变化的信道。

## 1　只用两侧边缘的有限检验

对联合律 \(P\) 和独立边缘 \(S=P_X\otimes P_Y\)，
取两个 \(n\) 维实向量读数 \(F(X),G(Y)\)，在各自真边缘满足
\[
 E\exp(u\cdot F)\le e^{\|u\|^2/2},\qquad E\exp(u\cdot G)\le e^{\|u\|^2/2}
                   \quad(u\in\mathbb R^n).
\]
若有 \(r\) 个概率乘积的非负混合 \(Q\) 满足 \({\rm TV}(P,Q)\le\epsilon\)
（TV 为一范数的一半），令 \(H=F\cdot G\)。任意 \(a>0\) 有
\[
   \boxed{\quad a\sqrt{[P(H\ge a)-3\epsilon]_+}
             \le \sqrt n+\tfrac12+4(\log r+\sqrt2).\quad}            \tag{S1}
\]
没有要求各个混合分量的边缘与真边缘相等。该界对有符号分解一般不能照搬。

给 \(Q\) 两边分别乘 \(\min(1,dP_X/dQ_X)\)、\(\min(1,dP_Y/dQ_Y)\)，
在奇异部分取零。得到的次概率 \(Q'\le Q\) 两边被真边缘支配，
共删至多 \(2\epsilon\)。乘积结构保留，写为
\(Q'=\sum_i a_i\mu_i\otimes\nu_i\)，分量均归一，去掉零权。
则 \(D(\mu_i\Vert P_X), D(\nu_i\Vert P_Y)\le\log(1/a_i)\)。

对任意 \(\mu\ll P_X\)，记 \(M=E_\mu FF^\top\)。
对于半正定 \(A\)，\(\|A\|_{\rm F}=1\)，由辅助标准正态积分、次高斯上端，
\[
 \begin{split}
 \log E_{P_X}\exp[\lambda(F^\top AF-\operatorname{Tr}A)]
    &\le-\tfrac12\log\det(I-2\lambda A)-\lambda\operatorname{Tr}A\\
    &\le\lambda^2/(1-2\lambda),\quad 0<\lambda<1/2 .
 \end{split}
\]
第二步逐特征值展开，二次以上幂和至多一。
取 \(A=M/\|M\|_{\rm F}\)（\(M=0\) 平凡）、\(\lambda=1/4\)，
由 Jensen 的熵不等式得
\(\|M\|_{\rm F}\le\sqrt n+4D(\mu\Vert P_X)+1/2\)。
每个乘积下 \(E H^2\) 是两边二阶矩矩阵的迹配对。
权重 \(a_i\) 下 \((\log(1/a_i)-\log r)_+\) 的尾质量至多 \(e^{-t}\)
于阈值 \(t\ge0\)，因此二范数至多 \(\sqrt2\)。Minkowski 给
\[
       \left(\int H^2dQ'\right)^{1/2}
                  \le\sqrt n+\tfrac12+4(\log r+\sqrt2).
\]
对事件 \(H\ge a\) 用 \(Q'(H\ge a)\ge P(H\ge a)-3\epsilon\) 即得。

## 2　误差趋零时的首常数

设一列 \(s\to\infty\) 满足 \(\sqrt n=o(s)\)，在 \(P\) 下有
\[
     H/s\ge1-o_{\rm prob}(1),\qquad
        [\log(dP/dS)]_+=o_{\rm prob}(s).
\]
则对于任意一列 \({\rm TV}(P,Q)\to0\) 的上述乘积混合，
\[
                     \liminf\frac{\log r}{s}\ge1.                   \tag{S2}
\]
证明可限于 \(\log r=O(s)\) 的子列。把 \(Q'\) 中 \(a_i<1/(sr)\)
的项再删去，损失至多 \(1/s\)，再归一为 \(\bar Q\)。
其总变差误差仍趋零。上节的二阶矩界给 \(E_{\bar Q}H^2=O(s^2)\)，
因而 \(E_{\bar Q}H\ge(1-o(1))s\)，罕见负值由 Cauchy 控制。
又因每个分量对真边缘的密度至多 \(1/a_i\)，
\(d\bar Q/dS\le (1+o(1))sr^2\)。对任意固定 \(\delta>0\)，
令 \(E=\{\log(d\bar Q/dS)>2\delta s\}\)。则
\[
  P(E)\le P\{\log(dP/dS)>\delta s\}+e^{-\delta s}=o(1).
\]
\(\bar Q(E)\to0\)，由统一的 \(O(s)\) 对数上端，\(D(\bar Q\Vert S)=o(s)\)。

以 \(J\) 为 \(\bar Q\) 的分量标号，线性次高斯界给
\(\|E_\mu F\|^2\le2D(\mu\Vert P_X)\)。给 \(J\) 独立后，
\[
 E_{\bar Q}H
 \le E_J [D(\mu_J\Vert P_X)+D(\nu_J\Vert P_Y)]
 = I_{\bar Q}(J;X,Y)+D(\bar Q\Vert S)\le \log r+o(s).
\]
这一证明允许 \(\epsilon\to0\) 任意慢，未要求它小于 \(s/n\)。

## 3　有隙的二点乘积模型

取每个位置相同的对称二态转移
\(\frac12\left(\begin{smallmatrix}1+t&1-t\\1-t&1+t\end{smallmatrix}\right)\)，
\(0<t<1\)，取 \(n\) 个独立位置。全谱第一正能 \(-\log t\) 与 \(n\) 无关。
在长 \(R\) 的真圆上相隔 \(b\) 两片，逐坐标为均匀符号对，
\[
        q_b=E X_iY_i=\frac{t^b+t^{R-b}}{1+t^R}.
\]
取 \(q_b\to0,\ n q_b^2\to\infty\)，令 \(F=X,G=Y\)。
则 \(H=\sum_i X_iY_i\) 的均值为 \(n q_b\)，方差至多 \(n\)。
信息密度是 \(\sum_i\log(1+q_bX_iY_i)\)，均值
\(n[(1+q_b)\log(1+q_b)+(1-q_b)\log(1-q_b)]/2\sim n q_b^2/2\)，
方差 \(O(n q_b^2)\)。由 (S2)，
\(\log r\ge (1-o(1))nq_b\)。

当 \(b=o(R)\)，这一首常数可以取到。将 [RANK (R5)](RANK.md) 用于
前半个间距 \(b/2\)，允许此二态模型的正半步。此时 \(q_{b/2}^2\sim q_b\)。
在 (R2) 用一般拆分
\(\omega\le P(D_{b/2}>\tau-u)+e^{-u}\)，\(u\to\infty,\ u=o(nq_b)\)。
按上面的均值和方差取 \(\tau=(1+o(1))n q_b/2\) 使 \(\omega\to0\)。
再取 \(\log r=2(1+2b/R)\tau+o(nq_b)\)，其中最后的正余量趋无穷，
\(\delta\) 充分慢地趋零。真实对径字典的平均误差趋零。于是
\[
          \boxed{\quad\log r_{\rm positive}\sim n q_b\quad}        \tag{S3}
\]
按所有误差趋零序列的下端和一个达到序列理解。
这是在该变化参数族上的生成成本，并不意味着固定 \(r\) 近似误差为零。

作具体比较，\(R=4^\ell,\ n=R^3,\ t=2^{-1/2},\ b=2\ell\)。
间距 \(b\) 时信息典型值约 \(R^2/2\)。
在 \(\lfloor\gamma b\rfloor\)，\(1\le\gamma\le2\)，
所需非负混合的对数秩为 \(\Theta(R^{3-\gamma/2})\)。
所以任何固定 \(\gamma<2\) 都不能在一般情形保住 \(R^{2+o(1)}\) 的代价。
在原间距 \(b\) 上可以用有符号近似保住这个幂。
具体地，逐元根的单坐标 Schmidt 小权为
\(\eta=(1-\sqrt{1-q_b^2})/2\)。保留至多 \(\lceil n q_b^2\rceil\)
个小权的项，平方损失为相应二项上尾，趋零。对数秩
\(O(n q_b^2\log n)=R^{2+o(1)}\)。把这个振幅逐元平方，
普通秩至多平方，仍保持该幂且联合律的一范数误差趋零。
逐元非负、允许有符号分解与非负分量混合这三个条件要逐项区别。

这个模型用于检验有限热核通则，未实现四维连续 Lorentz 协变或原 Wilson 作用。

## 4　真实 Wilson 片可以用的次高斯读数

在偶周期盒的同一时间片上取一组不共面的活动边，给定所有其余原场，
它们的热浴条件律按边相乘。每边取一个范围在 \([-1,1]\)
的局部读数，在该条件律下减均值。选读数时不看其它活动边。
每项长度仍至多二，独立 Hoeffding 界给整个向量的上述线性次高斯界。
再给完整单片取条件均值，Jensen 保留同一上端。可以再作规范平均。
这样得到只读片的 \(F\)，另一侧用同一方法得 \(G\)。
每一端的投影分别按自己的真实条件律计算，不能复用同一份内噪声。

有一个实际限制。若两读数均为未投影的全外部中心化残差，
对分离切口直接相乘往往恒零。要检验 (S1)，需要投影之后的片函数，
或由该片独立内臂实现它们。噪声无偏性本身也不足以把阈值事件
\(H\ge a\) 用带噪点值替代。这里给出了原作用的准入词族，
没有证明该族达到 (S2) 的信号前提。
