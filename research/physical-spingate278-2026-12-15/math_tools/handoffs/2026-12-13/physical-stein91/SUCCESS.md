# 只在一部分真场上成功即可

这里把大场、困难分支和更新失效放在同一个有界检验里。原始圆只取几个非常接近的物理周长。主结果 (29) 用**一次成功概率下端**，未对其余场的任何费用作矩估计。两份真实圆的初始化和指定联合律仍须正确。

## 1　一只普通圈的局部检验

原时间长 \(t\) 为偶数步，\(X,U\) 是其对径完整原片。\(Y\) 是 \(U\) 附近的一份带报告，设
\[
        \delta_t=I(X:U\mid Y),\qquad
        \mu=\mathcal L(Y),\quad
        f_x=dP_{Y\mid X=x}/dy,\quad f=d\mu/dy.
\]
在 [GAUGE](GAUGE.md) 的 (6) 下，取任意联合生成的 \(Z\)，只要求
\[
                        P_{XZ}\le e^B P_X\otimes\mu .               \tag{21}
\]
这里 \(B\) 是对数密度比上界。只给小的平均信息一般不足以保证 (21)。假设某事件 \(\mathcal E\) 的概率为 \(p>0\)，在其上存在顶点规变 \(g\) 和一份预定列表 \(\mathcal A\) 内的符号改接 \(\sigma\)，使
\[
           \sum_{e=(v,w)}|Y_e-g_v(\sigma_e Z_e)g_w^{-1}|\le D.
\]
符号和规变可根据全样本选择。事件可读整条轨迹，只要求它用的是同一联合生成律。则
\[
 \boxed{\displaystyle
      S_t\le B+\log|\mathcal A|+2 L D
                       +3\log(1/p)+\delta_t/p.}                    \tag{22}
\]

证明。取 \(q(y)=|\mathcal A|^{-1}\sum_{\sigma\in\mathcal A} f(\sigma y)\)。它与 \(f_x\) 一样满足 (6)，且规变不变。\(i_q(x,y)=\log(f_x(y)/q(y))\)。由 (21) 及在每个固定符号下的 Haar 换元，
\[
 E[{\bf1}_{\mathcal E} e^{i_q(X,Y)}]
  \le e^{2LD+B}\sum_{\sigma\in\mathcal A}
     \int P_X(dx) \int dy\,f(\sigma y) f_x(y)/q(y)
  =e^{2LD+B}|\mathcal A|.
\]
因此 \(E[i_q\mid\mathcal E]\le2LD+B+\log|\mathcal A|+\log(1/p)\)。

记 \(d(x,y)=D(P_{U\mid X=x,Y=y}\Vert P_{U\mid Y=y})\)。它非负且 \(Ed=\delta_t\)。真对径表逐点开根所得算子的首奇异值是 \(e^{-S_t/2}\)。用乘积试向量，随后用亲和度在忘记 \(Y\) 时只增大，得到
\[
 \begin{split}
 e^{-S_t/2}&\ge \operatorname{Aff}
   (P_{XU},\,P_X\otimes\textstyle\int q(y)P_{U\mid Y=y}\,dy)\\
 &\ge \operatorname{Aff}(P_{XUY},\,P_X q(y)dy\,P_{U\mid Y=y})\\
 &\ge E\exp\{-(i_q(X,Y)+d(X,Y))/2\}.
 \end{split}
\]
最后一行是条件 Jensen。限制在 \(\mathcal E\)，再用 \(E[d\mid\mathcal E]\le\delta_t/p\) 即得 (22)。这条推导在取事件前已经完成 \(U\) 的条件积分。允许事件依赖 \(U\) 因为最后一行的非负读数仅依赖 \(X,Y\)，可返回联合律再限制。若直接取 \(Y=U\)，则 \(\delta_t=0\)，(22) 不需粗层输入。

## 2　用固定长度环判成功

令 \(\mathcal L_{\rm all}\) 为 [WORDS §1](WORDS.md) 那 \(168M+25P\) 个标量的平方差平均，这次在**单一配对**上取全表平均，不含场期望。假定
\[
                 \Pr(\mathcal L_{\rm all}\le z^2)\ge p_0>0.
\]
按该页 (15)，在至少 \(p_0/2\) 的样本上该条件与下式同时成立
\[
     M^{-1}\left(\sum_e t_e^{-6}
                         +\sum_p J_{v(p)}^{-6}\right)
           \le 224 b^6/p_0=:D_* .
\]
这里 \(b\) 是单边密度上端，\(E\) 下平均不超过 \(112 b^6\)。按 (16) 与总体 Cauchy，
\[
     \sum_e d_e \le 100 M D_*^{1/3}\sqrt{206}\,z=:D .
\]
当 \(z=0\) 时直接用非退化概率为一。中心曲率负号数 \(k_-\) 逐场满足
\[
 \frac{k_-}{P}
 \le\frac{5^{1/5}}{2^{6/5}}(47^{6/5}+6\cdot100^{6/5})
                           D_*^{2/5}(206 z^2)^{3/5}=:r_* .        \tag{23}
\]
这与 (16) 的求和证明相同，全部期望换为这份样本的空间平均。对每个容许的负号位置集以及三个绕圈号，预先各选一个可行的中心代表。由二项式和的熵上界，
\[
                \log|\mathcal A|
                         \le 3\log 2+P h_2(\min(1/2,r_*)).
\]
若 \(r_*<1/2\)，直接按独立负号率 \(r_*\) 的积概率下估任一所列位置集的质量即得。大于二分之一时用全体位置集。取 \(p\ge p_0/2\) 用 (22)。所以对于第 84 轮的带，若
\[
  M/R^3,\quad b,\quad 1+L,\quad 1/p_0\ \le e^{o(s)},\qquad
                        z=e^{-\alpha s},\quad \alpha>0,
\]
则
\[
 S_t\le B+R^3 e^{-\alpha s+o(s)}
                    +3\log 2+3\log(2/p_0)+2\delta_t/p_0 .        \tag{24}
\]
也可直接使用实际的转框后总距离和坏面计数，无需反演 (23)。这时不必给第一场的框架作概率截断。

## 3　同一原空间上的未读信息

这一节的带比 [THERMAL §2](THERMAL.md) 采用更宽的邻域。只为估 \(\delta_t\) 而增加，仍有 \(R^3 e^{o(s)}\) 根边。沿用 [第 84 轮 (Q5)–(Q11)](../../2026-12-12/physical-axis84/RECTANGLE.md) 的**一个变动轴**版本，步长按 [同轮 (U2)–(U3)](../../2026-12-12/physical-axis84/UV.md) 取
\[
 l(j)=\max\{i:d_i\le d_{j-1}/b_j^{D_1}\},\quad \lambda_j=1/d_{l(j)} ,
\]
\(D_1\) 是足够大的固定整数。若 \(l(j)=l(j-1)\) 取 \(r_j=\lambda_j/20000\)，否则取 \(r_j=\lambda_j/20\)，\(\rho_j=r_j/100\)。取 \(t\le R\) 为 \(4/d_v\) 的正整数倍，\(t\ge4\)。\(k\) 充分高且 \(l(k)\ge v,\ k<N\)。在第 \(k\) 层读出距 0 不超过 \(\rho_k\) 的全部原链接，向外至少扩三层邻胞，补上最末层空间边，组成矩形带 \(Y\)。可按原边起点扩 \(4/d_{k-1}\) 再向外对齐。则
\[
 \boxed{\displaystyle
    \delta_t\le \alpha_k E_t+C R^3 e^{-c b_k^2},
     \quad \alpha_k=C b_k^A\lambda_k\le e^{-c' b_k},
     \qquad M\le C R^3 d_k^3 b_k^{D_1+4}.}                       \tag{25}
\]
这些常数与 \(R,t,N,v\) 无关，取决于纸面输入。\(E_t=-S'_t\)。

核查。每层只有时间一轴需要把目标短圆延回原方体。所有 \(j>k\) 都有 \(l(j)\ge v\)，各弧数为偶整数。因而 (Q8) 前使用的延拓律就是 [原弧 (B1)](../../2026-12-12/physical-axis84/BRIDGE.md)，相对熵至多 \(R E_t\)。不使用 (Q4) 中为其他方向预留的加性常数。在 [同轮 (V1)](../../2026-12-12/physical-axis84/AREA.md) 上，给各弧按 (Q8) 的完整胞和共同钉值处理，再除以 \(R/\lambda_j\)，故 (Q8) 右侧可取
\[
 C b_j^A\lambda_j E_t+C R^3\lambda_j e^{-c b_j^2}.
\]
壳的其余层仍用 (Q9)–(Q11)，壳维数为零，两个端点各只用常数个小块。写 \(\eta_j\) 为 (Q6) 的上确界，即可得
\(\eta_j\le C b_j^A\lambda_j E_t+C R^3\lambda_j e^{-c b_j^2}+C\sum_{i>j}\eta_i\)。
由 (U3) 及 \(b_{j+1}-b_j\ge c_G\log 3\) 求和。因 \(\lambda_k\le b_k^{D_1}\log b_k/d_{k-1}\)、\(d_k/d_{k-1}\le\log b_k\)，首项系数和带边数有 (25) 的上端。

从 \(Y\) 起，逐层增给距 0 至多 \(\rho_j\) 的全部完整 \(j\) 胞直到顶层，顶层可还原 \(U\)。每层先从历史还原距 0 至多 \(2r_j\) 的 \(X_{j-1}\) 原粗边 \(V'\)。\(j=k+1\) 时直接从 \(Y\) 读，以后用上一层完整胞，因为 \(\rho_{j-1}\ge10r_j\)。在链式条件信息中先只留 \(V'\) 作为条件，把其余历史并给被比较的对侧，再增给完整 \(X_{j-1}\)。此后更粗历史只由它和独立新种子生成，可删去。\(V'\) 外的 \(X_{j-1}\) 输入锥、种子及对径 \(X\) 均在 (Q6) 允许的外部，常数个小块即可。这就给 \(\delta_t\le C\sum_{j>k}\eta_j\)。这里保留完整胞是必要的，单从 (3) 的互信息差式不能推出 (25)。

## 4　把平均能量项逐次消去

取 \(s\in4\mathbb N\) 趋于无穷，\(s\le R/2\)。给定预定的成功下端 \(0<\theta_s\le1,\ \log(1/\theta_s)=o(s)\)。定义
\[
 \begin{gathered}
       n_s=\lceil\sqrt{s}/\theta_s\rceil,\qquad
       v=\min\{i:d_i\ge s n_s\},\quad d=4/d_v,\qquad
       t_j=s-jd\quad(0\le j<n_s),\\
       k=\min\{i\text{ 高于固定下端}:
          b_i\ge\sqrt{s}\log(2+s)+\sqrt{s\log(1/\theta_s)}\}.
 \end{gathered}                                                    \tag{26}
\]
时钟给 \(b_k=o(s)\)，
\(\log d_v=O(\log s+\log(1/\theta_s))=o(b_k)\)。
事实上 \(d_v<s n_s\log b_v\) 只损失一个对数因子。故 \(l(k)\ge v\)，所有 \(t_j\in[s-4/s,s]\) 都可用 (25)，\(M/R^3,b,1+L\le e^{o(s)}\)。对每一格先取 \(N>k\)。在所有这些短圆用同一个原 \(\beta(N,p,N)\)。

**动力学输入。** 均匀抽一次 \(j\)，给定 \(j\) 在它的真实热圆上按 (21) 配对。假设对某个 \(\alpha>0\)，
\[
       \Pr_{j,{\rm fields}}\{\mathcal L_{\rm all}\le e^{-2\alpha s}\}
       \ \ge\ \theta_s,\qquad
                   B\le R^3 e^{-\alpha s+o(s)}+e^{o(s)}.           \tag{27}
\]
若用不同的 \(B\)，右端须同时覆盖所用的 \(j\)。不要求各根有共同的成功子事件。

则至少 \(\theta_s n_s/2\) 个时长的条件成功率不小于 \(\theta_s/2\)。对这些时长，(24)–(25) 同时给
\[
          S_t\le A+\tfrac{4\alpha_k}{\theta_s} E_t,\qquad
 A=R^3 e^{-\alpha s+o(s)}+e^{o(s)} .
\]
用凸性 \(E_t\le(S_{t-d}-S_t)/d\)。
将成功时长从小到大排列，第一处的 \(S_{t-d}\) 用 (V5) 的 \(C R^3\)，其后每处用上一成功时长的 \(S\) 上端。每步的乘数可取
\(q=4\alpha_k/(\theta_s d)\le e^{-c'' b_k}\)。
最终 \(s\) 至少与末次成功时长一样长，故
\[
 \boxed{\displaystyle
 S_s\le A/(1-q)+C R^3 q^{\sqrt{s}/2}
               \ \le\ R^3 e^{-\alpha s+o(s)}+e^{o(s)}.}           \tag{28}
\]
乘积项满足 \(-\log q^{\sqrt{s}/2}\gg s\)，因为 \(b_k\ge\sqrt{s}\log(2+s)\)。这一步只比较真实热函数。没有把明、暗两个时长的取样律相互替换。相邻时长的检验可以用不同配对。

由 [原相回传 (7)–(9)](../../2026-12-12/physical-cone83/CONE.md)，若 (27) 沿原提取的无界盒列、每盒任意细所选格成立，且 \(s=s_R\sim C_*\log R\)，则
\[
                 \boxed{\displaystyle
 \Delta_\xi\ge\min(\alpha,3/C_*)\quad\text{对每个指定支撑相}.}      \tag{29}
\]
先按固定 \(s\) 取两重下极限、再沿 \(s\to\infty\) 检验时，右端可直接用 \(\alpha\)。两种说法均要求 (27) 的误差具备所写限序。读数是同一场对的全字均值，不能用抽一次单字成功的概率替换它。若要从单字抽样认证一个场对，可在固定该场对后另用独立字索引给条件误差。每个读数在 \([0,4]\)，加性精度 \(\varepsilon\) 的失败率由 \(2\exp(-n\varepsilon^2/8)\) 上控。极小成功率和极小阈值仍真实消耗样本。

本页没有证明 (27)。它允许失败轨迹的所有标量差都达到最坏值，甚至允许成功率随 \(s\) 作次指数下降。此为物理上端的充分输入，不是已测的格上衰减率。

