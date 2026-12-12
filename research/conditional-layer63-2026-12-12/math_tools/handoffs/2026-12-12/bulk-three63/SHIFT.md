# 随机平移消去大曲率饱和

采用 [BRIDGE (420)–(421)](BRIDGE.md) 的三张真实圆混合。此页不再使用其 \(\eta\) 与 \(J_+\)。设最短时间臂 \(b=t/2\)，选整数 \(m\ge1\) 和盒长 \(s\)，满足
\[
             m\ge s+2,\qquad 2(2m+2s+4)\varepsilon<b .             \tag{436}
\]
例如固定正物理 \(t\) 且 \(s\) 至多 \(\beta\) 的固定幂，取 \(m=\lfloor b/(8\varepsilon)\rfloor\) 最终成立。记第一臂的两端同时向其内部移动 \(j\) 个原步后的两缝为 \(x_j,y_j\)。原两缝为 \(x_0,y_0\)。令
\[
     r_j=r_{-2j\varepsilon}(x_j,y_j),\qquad v_j=E r_j^2 .
\]
此处下标 \(-2j\varepsilon\) 表 (421) 的两核长度同时缩短 \(2j\varepsilon\)，保留分母，公共指数因子在比值内消去。特别 \(r_0=r\)，\(v_0=\tanh(J/4)\)。

## 1　精确余量

从原两缝沿第一臂向内，各保留 \(j\) 步的全部原坐标与当前两端片。可把第二臂、第二标签及额外独立随机数也加入。保留信息记为 \(\mathcal G_j\)，不直接报告第一臂长或第一标签。给定这些信息时，剩下的第一臂按原 Haar 积分恰给 \(K_{b-2j\varepsilon}\) 或 \(K_{c-2j\varepsilon}\)。二者原分母不变，故
\[
   E[\sigma_1\mid\mathcal G_j]=r_j,\qquad
   E|r_{j+d}-r_j|^2=v_{j+d}-v_j\ge0,\qquad
                        v_j\le1 .                                 \tag{437}
\]
等式只在剩余第一臂为正格步时使用。两臂标签在给定原两缝后条件独立是加入第二臂不改变后验的原因。

取 \(j\) 在 \(m,\ldots,2m-1\) 中独立均匀并报告。对 \(1\le d\le s+2\)，
\[
     \frac1m\sum_{j=m}^{2m-1}(v_{j+d}-v_j)
                           \le \frac{d}{m}(1-v_0).                 \tag{438}
\]
这是非负增量的有限望远镜，每项最多算 \(d\) 次。无需控制谱斜率、近圆绝对熵或 \(J\) 的上端。此处 \(1-v_0\) 当 \(J\) 大时本身呈指数小，保留这个因子至关重要。

## 2　任意局部实验的充分性质

对每个 \(j\) 设 \(\mathcal T_j\) 是两张移动缝各自前后至多 \(s+1\) 格原带上产生的报告。允许读完整切向周期，允许使用独立随机数，但不可使用第一标签或比这些带更远的原坐标。特别 \(\mathcal T_j\subseteq\mathcal G_{j+s+1}\)。假定已证
\[
 E\operatorname{Var}(r_j\mid\mathcal T_j)
                      \le A_s (v_{j+1}-v_j)                       \tag{439}
\]
且 \(A_s\) 不随 \(j\) 增长。写 \(\mathcal T=(j,\mathcal T_j)\)，
\(v_{\mathcal T}=E|E[\sigma_1\mid\mathcal T]|^2\)。则
\[
 \boxed{\qquad
       v_{\mathcal T}\ge v_0-\frac{2(A_s+s+1)}m(1-v_0),
      \qquad
       J_R(t)\le 4\operatorname{artanh}v_{\mathcal T}
                              +\frac{8(A_s+s+1)}m .
       \qquad}                                                     \tag{440}
\]
证明置 \(D=s+1\)。固定 \(j\) 时，\(E[\sigma_1\mid\mathcal T_j]=E[r_{j+D}\mid\mathcal T_j]\)。用 \(E[r_j\mid\mathcal T_j]\) 作预测，得
\[
 \begin{split}
 v_{j+D}-E|E[\sigma_1\mid\mathcal T_j]|^2
       &\le 2 E\operatorname{Var}(r_j\mid\mathcal T_j)
                                +2(v_{j+D}-v_j).
 \end{split}
\]
平均后用 (438)，得第一式。若 \(v_{\mathcal T}\le v_0\)，
\(\operatorname{artanh}v_0-\operatorname{artanh}v_{\mathcal T}
 \le (v_0-v_{\mathcal T})/(1-v_0)\)，比较 (420) 即得第二式。若 \(v_{\mathcal T}>v_0\) 则无需误差。有限格上 \(v_{j+D}<1\) 由正核得出。

## 3　原盒外墙的直接应用

以任一移动缝为中心，取边长至多 \(s\) 的四维原盒，逐个提升到局部坐标。两组盒各在自己缝的 \(s+1\) 格带内，内点与另一组相隔至少二格。所有盒内点的周期 \(\ell^\infty\) 距离彼此至少二。任一盒的活动边至多遇到一张缝。给定其外墙原边，按 [POISSON](POISSON.md) 逐盒作 (425) 的标记，不能找到小壳框架的盒直接保留。记 \(\mathcal T^0_j\) 为全部给定墙、标记、保留盒内部及未触碰的原缝边。只需保留含活动边的面上的外边，加上选择壳框架所需的外边。可额外给出两缝附近固定带中不属于活动集合的所有格边，均不使用标签。

给定 \(\mathcal T^0_j\)，删除盒的真实条件律正是 (431) 的乘积律。先在给定臂标签时按 Wilson 面作用的局部性证明。对于每一个可能的标签，含活动边的面及其价格完全相同，因此解除标签后该律仍然相同。取 \(f=r_j\)，\(k=r_{j+1}\)，后者只读两张内移一格的空间片，不读任何当前缝键。若需要，直接给定其余未触碰的相邻片原边。由 (431)、(437)
\[
        E\operatorname{Var}(r_j\mid\mathcal T^0_j)
                   \le C s^5\ell^6(v_{j+1}-v_j).                  \tag{441}
\]
\(r_j\) 的内部规范不变性和光滑性来自正整步的完整 Gauss 核。用同一实格点上的两缝作测试，完全不需知道 \(r_j\) 的紧致群导数上端。这里尚保留端帽和侧墙，后续的独立拒绝步骤会消去这些连续变量。

## 4　消去混合先验，保留长圆的微小差

令 \(P_{ij}\) 表报告 \(\mathcal T\) 在给定两臂长度为 \(i,j\in\{b,c\}\) 时的分布。这里改以两下标记臂长，平移步数记为 \(k\in\{m,\dots,2m-1\}\)，仍一并报告。取
\[
 \mathcal J_z=\mathcal J(P_{bb},P_{cc}),\qquad
 \mathcal J_r=\mathcal J(P_{bc},P_{cb}),\qquad
                   \Delta_m=2(A_s+s+1)/m
\]
及 (419) 的负二倍对数亲和度。式 (440) 给出不使用未知先验的两种上端
\[
 \boxed{\qquad
  J_R(t)\le
      \min\{ 4\max(\mathcal J_z,\mathcal J_r)+4\Delta_m,\
                        2\mathcal J_z+2\log2+2\log(1+\Delta_m)\}.
 \qquad}                                                           \tag{442}
\]
确实，令 \(z=e^{-J/2}\)。第一标签为均匀二元符号，报告给它的两份条件律为
\[
   Q_+=(P_{bb}+zP_{bc})/(1+z),\qquad
   Q_-=(P_{cc}+zP_{cb})/(1+z) .
\]
用共同支配测度下的密度，定义
\[
 D(p,q)=\tfrac12\int\frac{(p-q)^2}{p+q},\qquad
                 1-D(p,q)=\int\frac{2pq}{p+q}.
\]
零分母处按零。则 \(v_{\mathcal T}=D(Q_+,Q_-)\)。平方除以线性函数为凸，故 \(D\) 联合凸。由 Cauchy，\(1-D(p,q)\ge(\int\sqrt{pq})^2\)。因此
\(v_{\mathcal T}\le 1-\exp[-\max(\mathcal J_z,\mathcal J_r)]\)，
又 \(\operatorname{artanh}(1-e^{-x})\le x\) 对 \(x\ge0\)，得第一式。对第二式用 \(2pq/(p+q)\) 逐变量增且一次齐次，故
\[
       \frac{e^{-\mathcal J_z}}{1+z}
          \le 1-v_{\mathcal T}
               \le (1+\Delta_m)(1-v_0)
               =\frac{2z(1+\Delta_m)}{1+z}.
\]
整理即可。

在 \(P_{bb}\)、\(P_{cc}\) 上，两缝分别是各自真实圆上距对径位置 \(2k\varepsilon\) 的两张片。在 \(P_{bc}\)、\(P_{cb}\) 上都只读**同一长圆 \(R\)**，正向间隔分别为 \(b-2k\varepsilon,c-2k\varepsilon\)。后一个读数经反向时间识别，间隔是 \(b+2k\varepsilon\)。若通道在反向下等变，或对报告也作匹配的反向，则这里比较的是同一长圆上相差 \(4k\varepsilon\) 的两个间隔。后文的局部通道可直接作反向对称化，见 [REPORT](REPORT.md)。无需时间反向的第二式只涉及两个普通圆。可取 \(m=\lceil\varepsilon^{-1/2}\rceil\)，于是 \(m\varepsilon\to0\)，对任何 \(s\) 是 \(\beta\) 的固定幂且 \(\beta\asymp\log(1/\varepsilon)\) 时，上述两项误差中的 \(\Delta_m\to0\) 只需 \(A_s\) 至多多项式大。

若同时报告 \(k\)，每个亲和度是各 \(k\) 对应亲和度的算术平均，经 Jensen 可用逐 \(k\) 的 \(\mathcal J\) 平均来上控。因此切向平移也可以独立选择并报告。式 (442) 的方向依赖 (439) 的**上端**。若仅有任意局部统计量，通常只能从 (417) 得到相反方向。
