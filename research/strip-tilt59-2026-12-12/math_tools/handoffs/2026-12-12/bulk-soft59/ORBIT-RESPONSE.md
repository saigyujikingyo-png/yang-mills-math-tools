# 大热时间的基本面响应，在真实观测律下比较

采用 [ORBIT](../grid-innovation/ORBIT.md) 的固定紧连通半单群、粗图、\(N,c\)。原始联合变量记为 \(\omega\sim\mu\)，包括粗连接 \(q=q(\omega)\) 及观测输入 \(u=u(\omega)\)。假定 \((u,q)\) 的联合律在粗顶点各自独立的规范作用下不变。因而可在观测前另加随机顶点框架，给定 \(\omega\) 的观测密度即为该页的 \(p_q(y)\)。若输入变，要求同一联合分布中各输入都保有这个不变性。适用于 [STRIP](../grid-innovation/STRIP.md) 的中段粗边和两端原读数。

本页比较两个实验的真后验角梯度，不需要在 Haar 测度下把原边缘密度直接换成一。最后说明从时间零的梯度本身向大时间作收缩的限制。

## 1　导数余项及窗口

记 \(\lambda=e^{-2ct}\)。先用 [ORBIT (18)](../grid-innovation/ORBIT.md) 的
\(\widehat p_q=\exp(\lambda T_q)/Z_q\)，
\(\sigma=\min(c/2,2(c'-c))\)，其中 \(c'\) 为第二个不同的正 Casimir。以下还允许两种加强。

* 若粗图没有长度 5 的圈，则可取 \(\sigma=\min(c,2(c'-c))\)。确实长度 5 的连通支撑若无悬端则至多五个顶点。五顶点时全为二度，必为五圈。四顶点以下在无三角和重边时不可能有五边。因此删点展开的 \(O(e^{-5ct/2})\) 项改为 \(O(e^{-3ct})\)。四圈归一化比的修正仍为 \(O(e^{-4ct})\)。在 [STRIP](../grid-innovation/STRIP.md) 的中段网格里，空间周期的粗步数最终均大于 5，时间为开区间，所以没有五圈。基本 \(SU(2)\) 的 \(\sigma\) 可取 \(c\)。
* 对没有五圈的一般半单群，允许将主项换为
\[
       T_{q,t}(y)=
          \sum_p\sum_{0<c_\pi<3c/2} e^{-2(c_\pi-c)t}
                       \chi_\pi(q_p)\overline{\chi_\pi(y_p)} .
\]
仍以 \(\widehat p_q=\exp(\lambda T_{q,t})/Z_q\)，则可一律取 \(\sigma=c\)。入选标签只有固定有限个，系数及其角导数一致有界，后继层起点 \(3c/2\) 足以使四圈剩余导数为 \(O(e^{-3ct})\)。[ORBIT §3–4](../grid-innovation/ORBIT.md) 的加权 Poincaré 和交叉积分只用有限标签、正交及有界系数，均保持。

记
\[
        B=N e^{-4ct},\qquad \varepsilon=N e^{-(4c+2\sigma)t}.
\]
用 \(D\) 记所有观测边的角梯度，范数为全部方向平方和。令 \(H_q=\log(p_q/\widehat p_q)\)，\(h_q=D\log\widehat p_q\)。上面选择均有
\[
 \|D H_q\|_\infty\le C\sqrt\varepsilon,\qquad
 \|h_q\|_\infty\le C\sqrt B,\qquad
 \int (\sqrt{p_q}-\sqrt{\widehat p_q})^2dy\le C\varepsilon .         \tag{99}
\]
这里从单边到全体只乘了 \(O(\sqrt N)\)。固定 \(t\ge t_0(G)\) 且
\(\sqrt\varepsilon(1+B)\le c_0\) 足够小。尤其 \(B\) 至多为 \(\log N\) 的任意固定幂时，在充分大 \(N\) 下适用。

## 2　真后验与基本面后验

记
\[
 \nu(y)=E_\mu p_q(y),\quad
 m(y)=\frac{E_\mu[u p_q(y)]}{\nu(y)},\qquad
 \widehat\nu(y)=E_\mu\widehat p_q(y),\quad
 \widehat m(y)=\frac{E_\mu[u\widehat p_q(y)]}{\widehat\nu(y)} .
\]
它们均依 \(t\)。后验分别记为 \(\pi_y,\widehat\pi_y\)，在输入空间相对同一 \(\mu\) 取密度。所有 \(y\) 积分以概率 Haar 为参照，特别 \(d\nu_t=\nu(y)\,dy\)。

保留真实后验时，\(Dm=\operatorname{Cov}_{\pi_y}(u,D\log p_q)\)。因此直接由 (99)，
\[
  \int\|Dm-\operatorname{Cov}_{\pi_y}(u,h_q)\|^2\nu(y)dy
                             \le C\varepsilon\,E\operatorname{Var}(u\mid Y_t).
                                                                    \tag{100}
\]
这里 \(h_q=\lambda D T_{q,t}\) 只读该边相邻的基本面。若连后验也替换，则对每个二范数输入仍有
\[
 \boxed{\begin{split}
   \int \|Dm-D\widehat m\|^2 \nu(y)dy
      &\le C\varepsilon(1+B)^3\operatorname{Var}_\mu u,\\
   \int \|\sqrt\nu Dm-\sqrt{\widehat\nu}D\widehat m\|^2dy
      &\le C\varepsilon(1+B)^3\operatorname{Var}_\mu u .
 \end{split}}                                                       \tag{101}
\]
没有按 \(u\) 的上确界或最小后验分母计费。第二式可把两个实验的方向响应放入同一 Haar 二范数空间。

## 3　逐个真实起点的后验误差

先按每个 \(\widehat p_q\) 估计 \(H_q\)。由 [ORBIT §3](../grid-innovation/ORBIT.md) 的统一 Poincaré，置
\(X=H_q-E_{\widehat p_q}H_q\)，\(\psi(z)=E_{\widehat p_q}e^{zX}\)。
对 \(e^{zX/2}\) 使用 Poincaré 得
\[
                 \psi(z)-\psi(z/2)^2\le C\varepsilon z^2\psi(z).
\]
对实 \(|z|\le c/\sqrt\varepsilon\) 取小常数后迭代减半，
\(\log\psi(z)\le C'\varepsilon z^2\)。因每个固定有限格上 \(X\) 有界且中心化，迭代余项 \(2^k\log\psi(z/2^k)\) 趋零。由 \(E_{\widehat p_q}e^{H_q}=1\)，
\(-E_{\widehat p_q} H_q=\log\psi(1)\le C\varepsilon\)。所以
\[
                P_{\widehat p_q}(|H_q|>x)
                                \le C e^{-c x/\sqrt\varepsilon}.     \tag{102}
\]

现在固定任意另一输入连接 \(q_0\)。在联合基准律 \(\mu(d\omega)\widehat p_q(y)dy\) 上，乘以密度
\(W(y)=\widehat p_{q_0}(y)/\widehat\nu(y)\) 后，得到先从 \(\widehat p_{q_0}\) 抽 \(y\)，再从 \(\widehat\pi_y\) 抽输入的律。由 Jensen 及 [ORBIT (19)](../grid-innovation/ORBIT.md)，
\[
 EW^2=\int\frac{\widehat p_{q_0}^2}{\widehat\nu}dy
       \le E_\mu\int\frac{\widehat p_{q_0}^2}{\widehat p_q}dy
       \le e^{CB}.
\]
最后一步的主项为 \(O(N\lambda^2)\)，余项 \(O(N\lambda^3)\)。Cauchy 与 (102) 给倾斜后概率
\[
                  P_W(|H_q|>x)
                   \le\min(1,C e^{CB-c x/\sqrt\varepsilon}) .
\]
即从 \(x_0=C_0\sqrt\varepsilon(1+B)\) 开始有尺度 \(C\sqrt\varepsilon\) 的指数尾，\(C_0\) 取足够大。由于 \(x_0\) 有界，积分尾界得到
\[
 \sup_{q_0}\int\widehat p_{q_0}(y)
              E_{\widehat\pi_y}|e^{H_q/2}-1|^2\,dy
                           \le C\varepsilon(1+B)^2.                 \tag{103}
\]
具体地 \(|e^{H/2}-1|^2\le |H|^2 e^{|H|}\)，在 \(|H|\le x_0\) 上直接估计，在其余部分对 \(x^2e^x\) 的导数积分，得 \(C(x_0^2+\varepsilon)\)。这样，交叉积分的指数费用只进入尾的起点。

## 4　转到角梯度

在固定 \(y\) 时把
\[
    a=\sqrt{p_q(y)},\quad b=\sqrt{\widehat p_q(y)},\qquad
    n=a/\sqrt\nu,\quad n'=b/\sqrt{\widehat\nu}
\]
视作输入 Hilbert 空间 \(L^2(\mu)\) 中的向量。\(n,n'\) 是单位向量。记 \(d(y)^2=E_{\widehat\pi_y}|e^{H_q/2}-1|^2\)。则
\[
        \|n-n'\|_2\le2d(y),\qquad
        |\sqrt{\nu/\widehat\nu}-1|\le d(y),
\]
因为 \(d(y)=\|a-b\|_2/\|b\|_2\)。不妨先把 \(u\) 中心化。对固定的向量值分数 \(h=h_q\)，中心化配对为
\[
      \sqrt\nu\,\operatorname{Cov}_{\pi_y}(u,h)
                   =E_\mu[ua\,(h-E_{\pi_y}h)n] .
\]
由 \(\|h\|_\infty\le C\sqrt B\)，将 \(n\) 换为 \(n'\) 后，因
\(\int|n^2-(n')^2|\,d\mu\le2\|n-n'\|_2\)，相应向量因子的二范数变化至多 \(C\sqrt B\,d(y)\)。因此
\[
 \left\|\sqrt\nu\,\operatorname{Cov}_{\pi_y}(u,h)
                  -\sqrt{\widehat\nu}\,D\widehat m\right\|
       \le C\sqrt B\big(\|u(a-b)\|_2+d(y)\|ub\|_2\big).
\]
将第二项中的 \(\sqrt{\widehat\nu}\) 改成 \(\sqrt\nu\)，至多再损失 \(C\sqrt B\,d(y)\|ub\|_2\)。对 \(y\) 平方积分，第一部分由 (99) 和 Fubini 至多 \(CB\varepsilon\|u\|_2^2\)。第二部分按 (103) 逐 \(q_0\) 积分，至多 \(CB\varepsilon(1+B)^2\|u\|_2^2\)。结合 (100) 即得 (101)。

## 5　尾段总费用与物理块计数

若 \(T\) 已在第 1 节的窗口内，\(B_t,\varepsilon_t\) 随后均指数下降。因此两种 (101) 的左端都可从 \(T\) 积到无穷而右端只改常数，
\[
       \int_T^\infty\!\!\int
       \|\sqrt{\nu_t}Dm_t-\sqrt{\widehat\nu_t}D\widehat m_t\|^2dy\,dt
         \le C E_T\operatorname{Var}u,\qquad
                 E_T=\varepsilon_T(1+B_T)^3 .                      \tag{104}
\]
用 [ORTHOGONAL (10)](../grid-innovation/ORTHOGONAL.md)，真实尾部响应的平方范数至多 \(\operatorname{Var}u\)。于是对 \(u=X-Y\) 的整个后段或任意共同正交分组，换实验的平方能量误差至多 \(C(\sqrt{E_T}+E_T)\|X-Y\|^2\)。用 [DEFICIT (13)](../grid-innovation/DEFICIT.md) 可按原物理预算求和。这里要求两端使用同一个后验分母。

对各自自配对的平方根差也可保留。把每组的响应矩阵记为 \(U_i,V_i\)，另一个实验为 \(\widehat U_i,\widehat V_i\)，列数 \(r\)。按三角不等式和 (104)，
\[
 \left|\sqrt{\Lambda_{3,\rm tail}}
                  -\sqrt{\widehat\Lambda_{3,\rm tail}}\right|
  \le
    \left(\sum_i\|U_i-\widehat U_i\|_{\rm HS}^2/r\right)^{1/2}
       +\left(\sum_i\|V_i-\widehat V_i\|_{\rm HS}^2/r\right)^{1/2}
  \le C\sqrt{E_T}
\]
对两端各自归一化成立。第二种矩阵平方根距离也成立，可将该距离写成两矩阵在输出 Hilbert 空间幺正旋转下的最小 Hilbert–Schmidt 距离，用同一三角不等式。有限列时可把两个像空间和其正交余部同时嵌入同一个足够大的空间，极分解给出最小值。

在本中段图 \(N\) 至少为 \(L^3\) 除以某个 \(\beta\) 的固定幂。取 \(\sigma=c\)，且 \(B_T\le(\log N)^K\) 时
\[
                E_T\le N^{-1/2}(1+\log N)^{C_K}.
\]
对固定物理 \(A,R\) 的至多 \(A/(ab)\) 个传播块求和，\(\sum_{\rm 块} E_T=o_{A,R}(1)\)。把上一式的组距离在所有块上再取一次欧氏范数，结合真实 \(\sum_{\rm 块}\Lambda_3\le O_{A,R}(1)\)，得到自配对下端总和变化 \(o_{A,R}(1)\)。这解释了为何应在没有五圈的图上保留下一层之前的全部低 Casimir 标签。对原有符号差 \(\Lambda_1\)，只要 \(E_T\to0\) 已足够。

## 6　时间零的角梯度不具有这种传播上界

(101) 是同一热时间两个实验的比较。若试图仅从 \(E_{\nu_0}\|Dm_0\|^2\) 很小推出临界热时间的角响应也小，以下紧群模型给出反例。它具有规范不变的光滑正先验，且局部对数梯度有共同上界。

取 \(K\) 个互不共顶点的 \(SU(2)\) 四圈，可另加任意独立 Haar 边。用公平位 \(Z=\pm1\)，给定 \(Z\) 时原连接相对 Haar 的密度为
\[
                    \prod_{p=1}^K (1+\alpha Z\chi(q_p)),
                     \qquad 0<\alpha<1/2 ,
\]
其中 \(\chi\) 为二维基本表示字符。各圈积分为一。令输入为 \(Z\)，或等价地取原连接的函数 \(u=E[Z\mid q]\)。每一圈字符按四条热边衰减 \(e^{-2ct}\)，故给定 \(Z\) 的观测密度仍为上述形式，参数换为 \(d_t=\alpha e^{-2ct}\)。真实后验均值为
\[
               m_t(y)=\tanh H_t(y),\qquad
           H_t(y)=\sum_{p=1}^K\operatorname{artanh}(d_t\chi(y_p)).
\]
由两行 Hellinger 亲和度，
\[
     E_{\nu_0}(1-m_0^2)
       \le \left(\int\sqrt{1-\alpha^2\chi(g)^2}\,dg\right)^K
                   =\theta^K,\qquad 0<\theta<1 .
\]
这是按两行的调和平均不超过几何平均逐点积分。每根边的 \(H_0\) 导数一致有界，所以
\(E_{\nu_0}\|Dm_0\|^2\le C K\theta^K\)。

反之令 \(T=(\log K)/(4c)\)。在 \(t\in[T,T+1]\) 时
\(\alpha e^{-2c}/\sqrt K\le d_t\le\alpha/\sqrt K\)。给定 \(Z\) 后各圈独立，每项的均值为 \(O(d_t^2)\)，二阶矩为 \(O(d_t^2)\)，由 Haar 下字符关于零对称即得。因此 \(E H_t^2\le C_\alpha\)，有固定概率 \(|H_t|\le C_\alpha'\)。在每圈每条边
\(\|\nabla_e\chi(y_p)\|^2=4-\chi(y_p)^2\)，且给定 \(Z\) 的 \(\chi^2\) 均值仍为 1。独立有界变量的方差界给 \(\sum_p(4-\chi(y_p)^2)\ge 2K\) 的概率趋于一。两事件交集有固定正概率。在此交集上
\[
       \|Dm_t\|^2
       =4(1-m_t^2)^2d_t^2
            \sum_{p=1}^K\frac{4-\chi(y_p)^2}{(1-d_t^2\chi(y_p)^2)^2}
          \ge c_\alpha>0.
\]
故真实观测律下临界热窗的角能量及其单位时间积分均有正下界。初始梯度到临界窗不存在只损失图大小固定幂的普遍上界。这个反例没有实现原 Wilson 传播，它指出要排除相同滞后现象需要额外的原动力学信息。
