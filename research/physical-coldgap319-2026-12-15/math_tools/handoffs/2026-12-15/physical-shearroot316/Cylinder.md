# 竖层相似变换的最优值与真实谱的分离

2026-12-31。沿 [Prism412 §4](Prism.md)、[Mixed405 M1–18](Mixed.md) 的同史前件。本文给出一个能在 Wilson 原格直接计算的下界，以及一个可精确取极限的局部张量族。**同一正半群、共用逐行分解和局部镜像，不能保证通过优化 Prism412 (13) 的单腿相似消掉首指数。** 第 6 节允许余段整字空间也独立作任意可逆相似，模型的最优上端仍多出线性误差。同一族的真实竖层绝对谱却恰好回到平台。模型横向只有两列，纵横物理加细不同。第 7 节把真正 Wilson 原格的三权最优值化成短圆柱半周扭转的二次型。第 5、7 节的充分条件尚未在 Wilson 原场验证。

## 1　允许两个独立正定权重

固定有理 \(0<b<1\)、\(Y=s(1-b^2)>2b\)，记
\[
 d=(Y-b)/2,\qquad e=(Y+b)/2.
\]
两块各宽 \(1/2\)。记 \(X=(l,r)\) 为 P 的左右整边，Q 的左右整边为 \((r,J),(j,l)\)，字均由下至上。两块的顶、底边均从左往右读。写 \(P_X,Q_{XJj}\) 为从底边到顶边的实矩阵，竖层及普通圆柱为
\[
 M_{UVJ,zyj}=\sum_X (P_X)_{Uy}(Q_{XJj})_{Vz},\qquad
 D_d=\sum_X P_X\otimes P_X,\quad
 D_e=\sum_{X,J,j} Q_{XJj}\otimes Q_{XJj}.
 \tag{1}
\]
在普通圆柱第二份半圆上始终用同一个反序兼换面操作。\(D_d,D_e\) 同属一个自伴偶步半群。以实矩阵的行列次序向量化，\(D_t\) 也表示 \(X\mapsto\sum_i B_i X B_i^t\)。记
\[
 C_t=\sum_i |B_i\rangle\langle B_i|,\qquad
 K^2=\operatorname{Tr}_2 D_d,\quad Z_d=\operatorname{Tr}D_d.
\]
在 \(t=d\) 时取 \(B_i=P_X\)，在 \(t=e\) 时取全部 \(Q_{XJj}\)。特别
\[
 (C_d)_{Uy,U'y'}=(D_d)_{UU',yy'},\qquad C_d|I\rangle=|K^2\rangle .
\]
下文可限制到 \(K\) 的支撑。确实 \(D_d,D_e\) 有相同支撑，且与两份交换对易。若 \(u\in\ker K\)，则 \(u\otimes v,v\otimes u\) 对任意 \(v\) 都在两只圆柱的核中。由 \(\langle u\otimes u,D_t(v\otimes v)\rangle=\sum_i(u^tB_i v)^2\)，各块在所去部分均为零。

对任意实正定 \(A,B\)，以 \(A^{-1/2}\otimes B^{1/2}\otimes I\) 作相似，输入次序 \(z,y,j\) 给
\[
 P'_X=A^{-1/2}P_X B^{-1/2},\qquad
 Q'_{XJj}=B^{1/2} Q_{XJj} A^{1/2}.
\]
设 \(C_d\preceq A\otimes B\)。这恰说从 \(X\) 到 \((U,y)\) 的 \(P'\) 展平为收缩。记 \(\mu_i\) 为 \(M\) 的特征值。按 Prism412 (13) 只取这一次收缩，有
\[
 \sum_i|\mu_i|^2\le \|M'\|_2^2
 \le\sum_{X,J,j}\|Q'_{XJj}\|_2^2
 =\langle B,D_e A\rangle .
 \tag{2}
\]
下标 2 代表 Hilbert–Schmidt 范数。若原来展平范数为 \(c>0\)，把两权各乘 \(c\) 就化为上述情形，标量费用完全一样。任意实可逆的两个单腿相似也只多出外侧正交变换。此处仍让余段腿保持恒等。

**两权可同时换成一个。** 设 \(G=A\#B=A^{1/2}(A^{-1/2}BA^{-1/2})^{1/2}A^{1/2}\)。因 \(D_d=D_d^t\)，按 (1) 重排得 \(C_d\) 与交换对易。所以 \(C_d\preceq B\otimes A\) 也成立。两上端取正矩阵几何平均得
\[
 C_d\preceq G\otimes G,\qquad
 \langle G,D_eG\rangle\le\langle B,D_e A\rangle .
 \tag{3}
\]
第一式用几何平均对两元的单调性。固定首元由平方根保序，交换对称性由 \(G A^{-1} G=B\) 的唯一正解得到，半正定下端可先两边同加 \(\epsilon I\)。第二式可直接写 \(G=A^{1/2} U B^{1/2}\)，其中 \(U\) 正交。将两个 \(G\) 都这样代入 \(\sum_i\operatorname{Tr}G Q_i G Q_i^t\)，对 \(U B^{1/2}Q_i A^{1/2}\) 和 \(U B^{1/2}Q_i^t A^{1/2}\) 的乘积迹作 Cauchy。两组平方和分别为 \(\langle B,D_e A\rangle\) 和 \(\langle A,D_e B\rangle\)，由自伴性相等。

## 2　用普通首向量给最优上端作下界

取 \(D_e\) 的首向量 \(F\succeq0\)，\(\operatorname{Tr}F^2=1\)，首值 \(\lambda_e\)。有限维可直接把 \(D_e\) 的最高谱投影作用于 \(I\)。该投影是 \((D_e/\lambda_e)^k\) 的极限，完全正且非零，不会消去 \(I\)。假定 \(Z_d,\lambda_e>0\)。定义
\[
 \mathcal F_d(F)=
 \frac{\big(\operatorname{Tr}[(K F K)^{2/3}]\big)^3}{Z_d^2}.
\]
则
\[
 \boxed{\quad
 0\le\mathcal F_d(F)\le1,\qquad
 \lambda_e Z_d\mathcal F_d(F)
 \le \inf_{C_d\preceq A\otimes B}\langle B,D_e A\rangle
 \le\lambda_e Z_d .\quad}                                          \tag{4}
\]
上界由 [Prism412 (12)](Prism.md) 取 \(A=B=K\)。为证下界，用 \(C_d|I\rangle=|K^2\rangle\) 和正性，
\[
 Z_d^{-1}|K^2\rangle\langle K^2|\preceq C_d\preceq G\otimes G .
\]
令 \(H=G^{-1/2}K^2G^{-1/2}\)，即有 \(\operatorname{Tr}H^2\le Z_d\)。令 \(N=G^{1/2} F G^{1/2}\)，则 \(KFK\) 和 \(H^{1/2}N H^{1/2}\) 等谱，由 \(G^{-1/2}K\) 的极分解即得。在 \(H\) 的本征基上，先对凹函数取对角上端，再用标量 Hölder，
\[
 \operatorname{Tr}[(KFK)^{2/3}]
 \le\sum_i (H_{ii}N_{ii})^{2/3}
 \le(\operatorname{Tr}H^2)^{1/3}(\operatorname{Tr}FG)^{2/3}.
\]
结合 (3) 及 \(\langle G,D_e G\rangle\ge\lambda_e(\operatorname{Tr}FG)^2\) 得证。尤其当 \(K/\sqrt{Z_d}\) 本身就是首向量时，取此 \(F\) 即 \(\mathcal F_d=1\)，两端严格相等。该判据不要求 \(K\) 是标量。

**与原峰的关系。** 对固定正紧的 \(d,e\)，\(Z_d=h+O(1),\ \lambda_e=\exp(e a_*)\) 在同史原格极限成立。后一项可用 \(Z_{ke}^{1/k}\) 作上端，\((Z_{ke}/Z_e)^{1/(k-1)}\) 作下端，先固定 \(k\) 过原格，再取 \(k\to\infty\)。因此若要靠 (2) 最后一项本身达到 \(h+o(\log h)\)，沿所用原格近似至少须有
\[
 \mathcal F_d(F)\le \exp(-e a_*)+o(\log h/h).
\]
这里按同一物理层取相容上极限。这个必要条件只针对丢去收缩余量后的方法。即使它失败也不能推出非实根多。

## 3　同一局部张量使 (4) 恒取等

以下为可变色数的二维有限张量模型。横向整周有两列，取横格距 \(1/2\)，纵格距 \(\delta\downarrow0\)。格点张量本身有全部方格镜面对称，纵横的物理加细不相同。它检验同一圆柱、半群、两块共用逐行分解和局部反射所给的矩阵推论，**没有各向同性 Wilson 的共同细格极限**。

固定 \(m>1\) 和颜色数 \(n\ge2\)，置 \(a=1/m\)，取 \(\delta\) 使 \(d/\delta,e/\delta\) 及需要的较短步数为偶整数。设
\[
 2t^2=\frac{\exp(a\delta)-1}{n-1}=\omega,\qquad
 T_{lrdu}=(1-2t)\mathbf1_{l=r=d=u}
 +t\big(\mathbf1_{l=d,r=u}+\mathbf1_{l=u,r=d}\big).
 \tag{5}
\]
下文只用充分小的 \(t\)。全等时权一，恰有两种不同色相邻配对时权 \(t\)，其余为零。交换左右、交换上下、旋转九十度均不变。按 \((l,d)\) 对 \((u,r)\) 作对角镜像展平，矩阵为
\((1-2t)\Pi+t(I+|I\rangle\langle I|)\succeq0\)，其中 \(\Pi\) 投到相等色对。另一对角同理。

记 \((B_{lr})_{ij}=T_{lrji}\)，则 \(B_{ii}=|i\rangle\langle i|\)，\(B_{ij}=t(|i\rangle\langle j|+|j\rangle\langle i|)\) 对 \(i\ne j\)。每块按两边字从下到上相乘，最上行在最左。两列一步和时间 \(v\) 的普通圆柱为
\[
 D_{\rm step}=\sum_{lr}B_{lr}\otimes B_{lr}
     =(1-2\omega)\Pi+\omega(|I\rangle\langle I|+\Sigma),\qquad
 D_v=D_{\rm step}^{v/\delta},
 \tag{6}
\]
\(\Sigma\) 交换两列。一步在 \(|I\rangle\)、无迹对角、非对角对称、反对称四个子空间的特征值依次为
\[
 1+(n-1)\omega,\quad 1-\omega,\quad \omega,\quad -\omega.
\]
原一步有负根。这里的正半群确指同一偶步及其后极限。令 \(k=v/\delta\) 为偶数，得
\[
 Z_v=e^{av}+(n-1)(1-\omega)^k+n(n-1)\omega^k,
 \qquad K_v^2=(Z_v/n)I.
\]
后式是逐项偏迹。两列交换为负的热重 \(n(n-1)\omega^k/2\) 趋零。\(F=I/\sqrt n\)，故在每只原格已有
\[
 \inf_{C_d\preceq A\otimes B}\langle B,D_e A\rangle=e^{ae} Z_d .  \tag{7}
\]
取尽纵格后，在相等色对子空间上得到实正半群
\[
 D_v=e^{av}\Phi+e^{-av/(n-1)}(\Pi-\Phi),
 \qquad \Phi=|I\rangle\langle I|/n .
\]
它的完全正性也可直接从对角向量的正矩阵读出。于是对全部固定正紧时间，
\[
 Z_v=e^{av}+(n-1)e^{-av/(n-1)}=n+O(1),\qquad
 \sum_i \lambda_i^2 e^{v\lambda_i}=O(1),
\]
此处 \(\lambda_i\) 是指数。\(h=n\)，\(Z(v)=2n\) 的晚时交点满足 \(v\sim m\log n\)。先固定 \(m\)，再取晚层 \(n\to\infty\)，(7) 多出 \((e^{e/m}-1)n+O(1)\)。即使 \(b\) 取任意预定指数小区间内的非零有理数、\(s\) 为任意固定大数，结论仍成立。每一层先选实际有理形状再送 \(\delta\downarrow0\)。

同一模型也使单普通圆柱的 \(\langle K_1,D_1K_1\rangle-\operatorname{Tr}D_1^2\) 等于 \((e^{1/m}-1)n+O(1)\)。这说明仅凭普通时间谱集中与半周平移接近恒等，不能给出该量的次对数上端。

## 4　同一族的真实竖层绝对谱却无损失

令 \(M_Y\) 是 (5) 的 (1) 层，令 \(\rho_i=\mu_i^2\)。对任何固定正有理 \(b,Y\)，\(Y>2b\)，都有
\[
 \lim_{\delta\downarrow0}\sum_i|\mu_i|^2=n,\qquad
 \lim_{\delta\downarrow0}\sum_i(\Im\mu_i)^2=0 .
 \tag{8}
\]
这里直接检验竖直推进，模型的横格距未必容纳另一向量 \((b,1)\)。未把模型解释成 Mixed405 的完整实表。

**按原圈换基。** 以格步计 \(v=b/\delta,\ D=d/\delta,\ E=e/\delta\)。一层按 \((1,E)\) 平移，空间周期 \((2,v)\)，故两层推进可取 \((0,D+E)\)。在 \(k\) 个两层上，令
\[
 H=k(D+E),\quad g=\gcd(v,H),\quad q=H/g,\quad p=v/g.
\]
取 \(p z+q w=1\)。原周期 \((2,v),(0,H)\) 可等价换成
\[
 (2q,0),\qquad(2z,g).
\]
所用整系数矩阵行列式 \(qw+pz=1\)。记 \(R_W\) 为 (5) 宽 \(W\) 的普通闭行一步，\(U\) 为一格循环平移。于是
\[
 \operatorname{Tr} M_Y^{2k}=\operatorname{Tr}(U^{2z}R_{2q}^{\,g}).
 \tag{9}
\]
平移正负由反射可互换。由于先固定 \(k,Y,b\)，\(p/q=b/(kY)\) 为既约正有理数，\(q\ge3\) 固定，\(g\delta=kY/q\) 固定为正。

**宽于两列时的普通迹。** 以 \(P_W\) 投到全部常色字。每只闭行的横字若发生变色，至少有两次，每次都带一个 \(t\)。故在固定 \(n,W\) 上
\[
 R_W=P_W+O(t^2),\qquad P_W R_W P_W=P_W+O(t^W).
\]
第二式因为常色到不同常色须每处变色，同一常色到自身则只有一种填法。对 \(W\ge3\) 和 \(g\asymp\delta^{-1}\)，这给 \(R_W^g\to P_W\)。具体从任意单位向量出发，前 \(g\) 步范数至多 \((1+C t^2)^g=O(1)\)。第一步后补空间分量均为 \(O(t^2)\)，常色分量每步改变量至多 \(C(t^W+t^4)\)，仅首步另付 \(O(t^2)\)。求和即趋零。因此 (9) 对每个固定 \(k\ge1\) 趋于 \(n\)。同样论证说明在任一固定更大整数横周长和固定正纵时长上，普通迹也趋于 \(n\)。

**排除小根逃逸。** 同一 \(b\) 以 \(Y/2\) 再作一层，取相容偶步。由两层竖直闭合对全部整数幂成立，\(M_Y^2\) 与 \(M_{Y/2}^4\) 的非零多重集相同。故
\[
 \sum_i|\rho_i|^{1/2}=\sum_i|\mu_i(Y/2)|^2
 \le e^{a(Y/2+b)/2} Z_{(Y/2-b)/2}=O_{n,b,Y}(1).
\]
按模排序后尾部一次绝对和可一致删去。每条子列均可再取逐根极限，其正整数幂和全为 \(n\)。展开 \(\sum_i \rho_i/(1-z\rho_i)=n/(1-z)\)，极点及重数给极限非零根恰为 \(n\) 份一。由一次绝对和保留及 \(2\sum(\Im\mu)^2=\sum|\mu|^2-\operatorname{Tr}M_Y^2\)，得 (8)。

这次线性误差完全可以出现在 (2) 的估计过程中。仅改 Prism412 (13) 的算子范数为首向量加权，或者优化两个单腿正定权重后仍丢弃第一次收缩的余量，都不能排除它。

## 5　保留余段的另一条原格检验

回到真实 Wilson 原格，不使用模型 (5)。仍按 (1)，令
\[
 P_{Uy,X}=(P_X)_{Uy},\qquad (Q_{Jj})_{Vz,X}=(Q_{XJj})_{Vz}.
\]
暂时不加权。令 \(P\) 的左右奇异基为 \(u_a,v_i\)，双方补全正交基，奇异值平方为 \(w_i\)，多出的均填零。置
\[
 R_{ai}=\sum_{J,j}|u_a^t Q_{Jj} v_i|^2.
\]
则直接保留 \(J,j\) 有精确差
\[
 \|M\|_2^2-\operatorname{Tr}D_d D_e
 =\sum_{a,i}(w_i-w_a)R_{ai}.
 \tag{10}
\]
事实上第一项是 \(\sum_{J,j}\|P Q_{Jj}^t\|_2^2\)，第二项是
\(\operatorname{Tr}C_d C_e=\sum_{J,j}\|P^t Q_{Jj}\|_2^2\)，由双腿重排的等距性得到。对第 1 节的 \(P',Q'\) 须注意转置。两展平在左边分别乘 \(A^{-1/2}\otimes B^{-1/2}\) 和 \(B^{1/2}\otimes A^{1/2}\)，故对 \(A\ne B\) 应先在 \(Q'\) 的 \((V,z)\) 上作一次交换，再计算 (10) 的 \(R_{ai}\)，奇异基和权同时由 \(P'\) 重取。确实 \((P')^t\Sigma Q'_{Jj}=P^t\Sigma Q_{Jj}\)，且 \(\Sigma C_d\Sigma=C_d\)，因此取平方和后第二项仍为 \(\operatorname{Tr}D_dD_e\)。下式只用未加权版本。

还可完全避开两套奇异向量的相对方向。置
\[
 G=\sum_{J,j} Q_{Jj}^t Q_{Jj},\qquad
 B_k=\sum_{i\le k}\big(\lambda_i(G)-\lambda_i(C_e)\big),
\]
按降序排非负特征值，缺项填零。对 \(w_i\) 同样排序，则
\[
 \boxed{\quad
 \sum_i|\mu_i|^2
 \le \tfrac12\{Z_M(2d,1)+Z_M(2e,1)\}
       +\sum_{k\ge1}(w_k-w_{k+1})B_k .\quad}                    \tag{11}
\]
证明只需对 \(\operatorname{Tr}(P^t P G)\) 用有序特征值内积上端。用分部求和把 \(G\) 的特征值换为 \(C_e\) 的，再对 \(\sum_i w_i\lambda_i(C_e)\) 用两平方平均，因 \(\operatorname{Tr}C_t^2=Z_M(2t,1)\) 即得。这里 \(G\) 是完整横边 Gram 矩阵对 \((J,j)\) 的偏迹，\(C_e\) 保留了另一侧的全谱。没有以任一项逐点大于另一项为前提。

**尚缺的输入。** 取 \(s=1\) 和充分小的 \(b_0\)，固定 \(\gamma>0\)。若 (10) 右端或 (11) 末项在同史原格上极限对全部有理 \(0<b\le e^{-\gamma T}\) 有共同上端 \(o(\log h)\)，则由普通紧盒和 [Prism412 §4](Prism.md) 对竖层模的识别得 \(\sum |r_i|\le h+o(\log h)\)。实际 \(\sum\Re r_i=Z(A,C)=h+O(1)\)，一次幂可在更短竖层删尾。故 \((\Im r)^2\le 2|r|(|r|-\Re r)\) 与 M7 给 \(I_p=o(\log h)\)，再用 M1–2。也可直接在原格先取非负模差，再用 Fatou。上述两个接缝量在 Wilson 上均待核，(4) 尚未给它们上端。

整个物理归约保留 [#314 Cut §1](../physical-farangle314/Cut.md) 的四维各向同性纯基本表示 \(SU(2)\) Wilson 同史，正边概率 Haar、反边取逆、每正面一次 \(\exp[-\beta_{\rm W}(1-\Re\operatorname{Tr}U_p/2)]\)，保留时间键、完整 Gauss 迹、整数重数、通量与指定支撑相。按各块实际四体积分摊共同减法。先定有限物理菜单和分母，再在相容偶步实张量上取尽面截断，按原提取加细扩盒。先固定充分大 \(m\) 再取晚层，最后才可对角增大。模型只检验矩阵推论，没有证明普通 S1、原峰完整三次幂或质量隙。

## 6　允许余段整字空间作任意独立相似，障碍仍在

对第 3 节模型，设 \(Y>3b\)。令 \(R\) 为余段整字空间上的任意实正定矩阵，允许与字反序 \(S\) 不对易，且完全不要求在各格点分解。用
\[
 A^{-1/2}\otimes B^{1/2}\otimes R^{1/2}
\]
作相似。仍以 \(C_d\preceq A\otimes B\) 控制 P 展平，(2) 右端改为
\[
 \mathcal J(A,B,R)=
 \sum_{X,J,J',j,j'}R_{JJ'}(R^{-1})_{jj'}
 \operatorname{Tr}(B Q_{XJj} A Q_{XJ'j'}^t).
\]
对每只相容格有
\[
 \boxed{\qquad
 \inf_{C_d\preceq A\otimes B,\ R>0}\mathcal J(A,B,R)
       =e^{ae}Z_d .\qquad}                                      \tag{12}
\]
因此在三个单独空间上任意选择实可逆相似，依旧不能改进 (7)。未涉及把三条腿混在一起的相似，也没有给 \(\|M'\|_2^2\) 本身作下界。

**几何平均保持可行。** 两组三元组各分量取几何平均仍可行。目标至多为原来两个值的算术平均，因为目标是 \(Q\) 在
\(B\otimes A\otimes R\otimes R^{-1}\otimes I_X\)
下的二次型。几何平均与张积、求逆相容，且不超过算术平均，最后一条由 \(\sqrt x\le(1+x)/2\) 作合同变换。令 \(S_d\) 表长 \(d\) 的字反序。对 (5)，上下反射后左右互换给
\[
 Q_{(l,r),Jj}^t=Q_{(S_d r,S_d l),S j,S J}.
\]
这里交换了 \(J,j\) 并同时倒序。故 \((B,A,S R^{-1} S)\) 有同一费用。两者取平均后可假设
\[
 A=B=G,\qquad S R S=R^{-1}.
 \tag{13}
\]
目标只会降低。

**颜色对称把两端化成标量。** (5) 对四腿同时作同一个带符号颜色置换 \(U\) 不变，每色总出现偶数次。故同时共轭 \(G\) 和 \(R\)，分别使用 \(U\) 和 \(U^{\otimes b/\delta}\)，保持可行、目标及 (13)。与其几何平均后 (13) 也保留。先依次用每个单色变号，变号互相交换，每步后的 \(G\) 与已做的每个变号对易，最终对角。再反复用一次循环的颜色轮换。对角元的对数每步与循环移位取算术平均，极限为常量，因为除常向量外各 Fourier 倍率模都严格小于一。余段矩阵始终在某个固定正定上下端之间，由几何平均保序即得。在每只有限格取收敛子列。由此只需下估 \(G=g I\) 的费用，此时可行性给 \(g^2\ge Z_d/n\)。

**上下各留一段。** 把 Q 的底、顶各切下长 \(b\) 的一块，中段长 \(e-2b\)。以 \(U_{r_0,j}\) 记底块，第一字是 \(r\) 的初段，第二字就是 \(j\)。顶块两字为 \(J,l_1\)，其中 \(l_1\) 是 \(l\) 的末段，矩阵为 \(U_{S l_1,S J}^t\)。两段余下的中间字分别完整遍历。令
\[
 \mathcal L_H(X)=\sum_{r_0,j,j'} H_{jj'} U_{r_0,j} X U_{r_0,j'}^t .
\]
按上述三段依次相乘，顶端得到 \(\mathcal L_{SRS}(G)\)，底端得到 \(\mathcal L_{R^{-1}}(G)\)。故由 (13)
\[
 \mathcal J(gI,gI,R)=g^2
 \langle W,D_{e-2b} W\rangle,
 \qquad W=\mathcal L_{R^{-1}}(I).
 \tag{14}
\]
若不先变换顶块反序，(14) 一般不成立。

最后记
\[
 H_{jj'}=\sum_{r_0}\operatorname{Tr}(U_{r_0,j} U_{r_0,j'}^t).
\]
这是正半定 Gram 矩阵。上下反射把 \((r_0,j)\) 变为 \((S r_0,S j)\) 同时转置，故 \(SHS=H\)。于是
\[
 \operatorname{Tr} W=\operatorname{Tr} R^{-1}H
   =\tfrac12\operatorname{Tr}(R+R^{-1})H
   \ge\operatorname{Tr} H
   =\langle I,D_b I\rangle=n e^{ab}.
\]
在 (14) 保留普通首向量 \(I/\sqrt n\)，得
\[
 \mathcal J(gI,gI,R)\ge
    g^2 e^{a(e-2b)}(\operatorname{Tr}W)^2/n
    \ge e^{ae} Z_d .
\]
取 \(G=K, R=I\) 达到该值，证毕。证明中所用的取极限只涉及单只有限格上选择权重，与物理加细无关。

## 7　Wilson 原格上余段权重的精确归约

对 (1) 的真实张量，\(Y>3b\)，\(e-2b\) 也取相容偶步。第 6 节的几何平均和分段仍能用，须补上半圆反序。令 \(L\) 作用于半圆上下边，执行反序和相邻两面交换，长 \(b,d\) 的竖边同类对合分别记为 \(S,S_d\)。在 \(D_t\) 的双块坐标中物理半周平移为 \(\Theta=(L\otimes L)\Sigma\)。任一半宽块 \(U_{l,r}\) 有
\[
 U_{l,r}=L U_{r,l} L,\qquad U_{l,r}^t=U_{S l,S r},
\]
第二式用对应高度的 \(S\)。于是
\[
 Q_{(l,r),Jj}^t=L Q_{(S_d r,S_d l),S j,S J}L .
\]
在 (12) 左端以同样方式定义 \(\mathcal J_*\)。用第 6 节的 \(\mathcal L\)，现在底块用真实高 \(b\) 的半宽块，则
\[
 \boxed{
 \mathcal J_* =
 \inf_{\substack{G,N>0,\ S N S=N^{-1}\\ C_d\preceq G\otimes L G L}}
 \langle W,\Theta D_{e-2b} W\rangle,
 \qquad W=\mathcal L_N(G).}
 \tag{15}
\]
确实，\(C_d\) 与 \(\Sigma\) 和 \(L\otimes L\) 均对易。三元组
\((L B L,L A L,S R^{-1} S)\) 可行且同价，和原三元组取几何平均后得到 \((G,L G L,N^{-1})\)。反向这些三元组本来就在原可行集合中。顶块矩阵为 \(L U_{S l_1,S J}^t L\)，所以 (14) 上端向量改成 \(L W L\)，下端仍是 \(W\)。由 \(W=W^t\succeq0\)，\(\operatorname{vec}(L W L)=\Theta\operatorname{vec}W\)，得 (15)。本节 \(L\) 只表示半圆上的对合。

即使允许三个复可逆单腿相似，(15) 和模型的 (12) 仍成立。极分解后只要考虑正定 Hermite 的 \(A,B,R\)。可行条件变成 \(C_d\preceq A\otimes\overline B\)，目标二次型的权为
\(B\otimes\overline A\otimes R\otimes\overline{R^{-1}}\otimes I_X\)。与逐项共轭三元组作几何平均，可行性保留，所得权实且目标不增。这里依赖原张量为实。

(15) 中 \(\Theta D_{e-2b}\) 在半周负号空间有负谱，不能直接丢掉这些项作首向量下界。反过来，若能在同一条件下构造 \(G,N\) 让 (15) 达到 \(h+o(\log h)\)，第 5 节的物理归约也成立。模型中 \(L=I\)，且有额外的颜色对称性，才得到 (12) 的精确数值。

## 8　独立复算

本目录运行 `python3 -IB cylinder.py`。仅用 Python 标准库和整数。取 \(t=1/c\)，每格权乘 \(c\)，所有比较保留同一格点总次数。45 组普通圆柱检查 (6) 与最优标量系数，18 组两列错位闭合另用逐行记忆传递复核，其中 4 组以互素换基后宽行再算。60 组两端不同的展平检查 (10)，故意漏掉转置时检出 51 组差异。9 组不与反序对易的整字权重检查 (14)，另核对 12,288 个转置块及 10,880 个宽行矩阵元。4 组非平凡换面对合另从整块独立检查 (15)，省去半周平移时全部检出差异。有限等式仅作查错，不代替几何平均最优性、无穷谱限序或 Wilson 物理输入。
