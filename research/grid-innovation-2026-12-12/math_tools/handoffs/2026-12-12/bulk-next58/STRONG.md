# 原粗律上的无权梯度

记 \(Q,\mathcal Q,\mu,\nu\) 如 [SKELETON](SKELETON.md)。取 \(4\le s\le c_*\beta^{1/16}\)，记 \(\Lambda_\beta=\log(2+\beta)\)。用 [FORCE](FORCE.md) 的等分提升 \(Y\)，令
\[
            A_i=\beta Y_i S,\qquad
            \mathcal C(Q)=\operatorname{Cov}_\mu((A_i)_i\mid Q).
\]
指标 \(i\) 含一条粗边和一个单位 Lie 代数基方向。这里取原条件力协方差，没有给粗变量加入独立噪声。

**结论。** 对任意预设 \(p>0\)，存在非负函数 \(Z_p(Q)\) 满足
\[
    \|\mathcal C(Q)\|_{\rm op}
       \le C_p\left(\frac{\beta^2}{s}
                        +\beta s^{18}\Lambda_\beta^4\right)+Z_p(Q),
                 \qquad E_\nu Z_p=o_R(a^p).                        \tag{75}
\]
故对任意有界光滑 \(F\)，令 \(M(Q)=E[F\mid Q]\)，
\(\delta=\|F-M(Q)\|_{2,\mu}\)，\(M_{\rm bd}\ge\|F\|_\infty\)，则
\[
 \boxed{\quad
 \frac{s}{\beta} E_\nu\|D M\|^2
 \le \frac C\beta E_\mu\|D_{\rm sk}F\|^2
      +C_p(\beta+s^{19}\Lambda_\beta^4)\delta^2
      +M_{\rm bd}^2o_R(a^p).
 \quad}                                                           \tag{76}
\]
这里 \(D_{\rm sk}\) 在原场的全部骨架小边上求导，\(D\) 在所有粗直边上求导，左端直接取原粗律的全体梯度平方和。证明不使用粗律本身有质量隙。

## 1　力的支撑和两个上界

对一条粗直边 \(j\) 将方向合为 Lie 代数向量 \(A_j\)。在 [SKELETON §3](SKELETON.md) 的树坐标中，它等于
\[
             A_j=\frac{\beta}{m_j}\sum_{e\subset j}\nabla_e S(V)
                                                                    \tag{77}
\]
其中 \(\nabla_e S(V)\) 先当作各细边可独立改变来求左旋导数，再代入树边和末根的实际数值。确实，沿该粗边的小边起点树路正好是原前缀。计算作用一阶变分时，将当前规范变换固定，前缀的伴随旋转即抵消提升方向中的逆旋转。因为作用在任意固定规范变换下不变，所得导数正是 (77)。这也说明力不依赖被积掉的树框架。

每个 \(A_j\) 只读该粗边起点胞及距离至多一格的粗胞，且 \(|A_j|\le C\beta\)。记 \(\mathcal P(J)\) 为接触粗边组 \(J\) 之任一组成小边的细面集合。对任意 \(J\)，有
\[
          \sum_{j\in J}|A_j|^2
            \le \frac{C\beta^2}{s}\sum_{p\in\mathcal P(J)}s_p .
                                                                    \tag{78}
\]
这是因 \(s_p=|1-U_p|^2/2\)，单边一阶变分至多 \(C\sqrt{s_p}\) 乘方向范数，再在整条粗边及至多六张邻面中用 Cauchy，每个细面至多计四次。

对任意数值向量 \(a=(a_j)\)，在任意一份孔外合格实坐标 \(z\) 中，
\[
      \left\|D_z\sum_j\langle a_j,A_j\rangle\right\|^2
                                \le C\beta^2 s^{-1}\sum_j|a_j|^2.    \tag{79}
\]
事实上原细场的一阶力表对原细边变分的导数矩阵按行列均只有常数个非零块，各块在整个紧群上有共同上界。将每条粗边上的 \(a_j\) 重复 \(m_j\) 次并除以 \(m_j\)，总平方至多 \(s^{-1}\sum_j|a_j|^2\)。从未固定细边实坐标到这些细边的映射按边分离、导数有界。由 (77) 得 (79)，即使所读其他邻边在孔内且角度很大也成立。

## 2　任意小孔近邻的骨架面作用

采用 [RELATIVE §2](RELATIVE.md) 的双副本条件分解，只冻结坏分支及其一圈邻胞，不冻结观测带。参数为
\[
             N=\lceil A_p s^{12}\rceil,\quad r_0=s^{3/2},\qquad
             D_0=\lceil C_* r_0\Lambda_\beta\rceil .
\]
此处 \(D_0\) 是合簇距离。由 [SPARSE (59)](SPARSE.md)，不满足稀疏条件的概率可取 \(o_R(a^{p'})\)，其中 \(p'\) 可预先任意大于 \(p\)。每个小孔 \(i\) 都来自少于 \(N\) 个粗胞的 \(D_0\) 邻接连通集。记
\[
   J_i=\{j:d(X_j,i)\le D_0/4\},
\]
\(X_j\) 是粗边 \(j\) 的起点胞。不同 \(J_i\) 互不交，因为不同孔相距至少 \(D_0-2\)，充分细时 \(D_0>8\)。每组大小至多 \(C N(1+D_0)^4\)。因此
\[
                    |\mathcal P(J_i)|\le C sN(1+D_0)^4 .
\]
只对这些细面计作用，不取邻域全部细胞体积。

对所有可能的上述 \(J_i\) 同时有
\[
       \sum_{p\in\mathcal P(J_i)}s_p
             \le C_{p'}\left(1+\frac{sN(1+D_0)^4}{\beta}\right)
                                                                    \tag{80}
\]
在两份的任一份原平衡边缘失效的概率为 \(o_R(a^{p'})\)。证明从一个粗胞起点出发，对连通集的生成树作深度优先游走，总形状数至多
\(L^4 N(2D_0+1)^{8N}\)。在本尺度 \(N\log(2D_0+1)=o(\beta)\)。对每个确定的 \(J_i\) 用 [SKELETON (32)](SKELETON.md) 再用指数 Markov，选择足够大 \(C_{p'}\) 即得。特别地，(80) 是对实际两份场的联合高概率断言，不要求任意交换后的冻结数据在每一种符号下仍高概率。

## 3　固定轨道上的力方差

在给定 \(Q\) 的两份独立样本上取
\[
        f=\sum_j\langle a_j,A_j^{(1)}-A_j^{(2)}\rangle ,
                 \qquad\sum_j|a_j|^2=1 .
\]
对每个稀疏轨道，符号 \(\eta\) 的律为 \(\pi\)，两份孔外自由坐标的条件律为 \(\gamma_\eta\)。写 \(u(\eta)=E_{\gamma_\eta}f\)。总交换使 \(E_\pi u=0\)。于是
\[
              E_{\rm orb}|f|^2
                  = E_\pi\operatorname{Var}_{\gamma_\eta}f
                                     +\operatorname{Var}_\pi u .
\]
由 [SKELETON (35)](SKELETON.md) 的自由凸盒 Poincaré 及 (79)，第一项至多 \(C\beta s^4\)。

对第二项用 [RELATIVE §4](RELATIVE.md) 的符号 Poincaré，
\(\operatorname{Var}_\pi u\le 2\sum_i E_\pi\operatorname{Var}_i u\)。
对每个 \(i\) 单独将 \(f=f_i^{\rm near}+f_i^{\rm far}\) 分成 \(J_i\) 和其余粗边，\(u\) 相应分开。于是
\[
 E_\pi\operatorname{Var}_i u
      \le 2E_\pi E_{\gamma_\eta}|f_i^{\rm near}|^2+
                  \tfrac12 E_\pi|\delta_i u_i^{\rm far}|^2 .        \tag{81}
\]
特别保留近项的实际条件权。若对近项取所有符号的最大值，就不能使用 (80) 的实际边缘计费。

**远项。** 对 \(j\notin J_i\)，\(A_j\) 的支撑不接触孔 \(i\)。在孔的两种指派间只须插值合格的邻接冻结坐标。用 [RELATIVE (71)](RELATIVE.md) 的边缘比证明，将其中第一带换成粗边 \(j\) 的常数个邻胞，即得
\[
 |\delta_i E_{\gamma_\eta}(A_j^{(1)}-A_j^{(2)})|
          \le C\beta^K e^{-c d(i,X_j)/r_0}.
\]
这里 \(K\) 为固定幂，\(|A_j|\le C\beta\) 已包括在内。也可直接对 (77) 用一次边界协方差插值。因 \(d(i,X_j)>D_0/4\)，先增大 \(C_*\)，右端组成的非负矩阵行和与列和都至多 1。逐行可对孔的全部位置求指数和，逐列用孔互不交，详见 [RELATIVE §4](RELATIVE.md)。故按矩阵 Schur 界，
\[
                         \sum_i |\delta_i u_i^{\rm far}|^2\le C .
\]

**近项。** 对每一对实际样本，Cauchy 给
\[
       |f_i^{\rm near}|^2
            \le 2\left(\sum_{j\in J_i}|a_j|^2\right)
                 \sum_{j\in J_i}(|A_j^{(1)}|^2+|A_j^{(2)}|^2).
\]
在两份均满足 (80) 时，用 (78) 并利用 \(J_i\) 不交，可得
\[
       \sum_i |f_i^{\rm near}|^2
         \le C_{p'}\big(\beta^2/s+\beta N(1+D_0)^4\big)
         \le C_{p'}\big(\beta^2/s+\beta s^{18}\Lambda_\beta^4\big).
                                                                    \tag{82}
\]
若作用超界，则用 \(C\beta^2 L^4\) 代替。这个最后的界也直接控制任意非稀疏轨道上的 \(|f|^2\)。

## 4　条件力上界与读数导数

将 (81) 在固定 \(Q\) 下按所有轨道及实际符号权平均。记 \(p_{\rm exc}(Q)\) 为两份在该条件下违反稀疏或 (80) 的概率。因为所有 (82) 的近项只对实际样本求期望，前述计算给
\[
   2\langle a,\mathcal C(Q)a\rangle=E[|f|^2\mid Q]
      \le C_{p'}(\beta^2/s+\beta s^{18}\Lambda_\beta^4)
                                          + C\beta^2 L^4 p_{\rm exc}(Q).
\]
所有上界对固定 \(Q\) 的每个单位 \(a\) 同时成立，包括看过 \(Q\) 再选的方向。\(E_\nu p_{\rm exc}=o_R(a^{p'})\)，取 \(p'>p+6\)，得到 (75)。

在 [FORCE (50)](FORCE.md) 对每个 \(Q\) 的所有单位方向求上确界。条件力的协方差项由
\(\sqrt{\operatorname{Var}(F\mid Q)\,\|\mathcal C(Q)\|_{\rm op}}\)
控制。第一项由 \(s^{-1/2}(E[\|D_{\rm sk}F\|^2\mid Q])^{1/2}\) 控制。复值函数可分两实分量。平方后用 (75)，例外项用
\(\operatorname{Var}(F\mid Q)\le M_{\rm bd}^2\)，得到 (76)。

## 5　两缝日程和群

对 [RELATIVE (63)–(65)](RELATIVE.md) 的平均及截断版本，以 [HEAT (47)](HEAT.md) 的原场全梯度上界代入，有
\[
 \frac{s}{\beta} E_\nu \|D M\|^2
       \le C_p\,\frac{\Delta}{b^2}
       \left[1+\beta s^{29}\Lambda_\beta^2+s^{48}\Lambda_\beta^6\right]
                        + M_{\rm bd}^2o_R(a^p).                      \tag{83}
\]
若 \(\Delta=O_R(ba)\)，充分日程为
\(b\gg\beta s^{29}\Lambda_\beta^2+s^{48}\Lambda_\beta^6\)。
例如 \(s\le c_*\beta^{1/16},\ b=\lceil\beta^4\rceil\) 时，主项为
\(O_R(a\beta^{-1}\Lambda_\beta^6)=o_R(a)\)。此处给的是粗边输入在自然因子 \(s/\beta\) 下的一阶预算，未假设粗律具有与此因子匹配的 Poincaré 常数。

同样估计适用于任一固定的紧连通矩阵群和忠实酉或正交表示。按 [STRIP §2](../grid-innovation/STRIP.md) 用一般群小指数坐标、图外直接判坏，Haar 负对数 Hessian 的有界负部由 \(c_G\beta s^{-5}\) 吸收。加权开盒、任意形状矩、交换符号及 [RELATIVE](RELATIVE.md) 都只用这些界和有限维乘积结构。(77) 只需伴随等距，(78) 直接用归一 Frobenius 弦长。(79) 取固定群的局部导数界。[HEAT (47)](HEAT.md) 的证明只用 [BLOCK](../coherent-tube/BLOCK.md) 的中介导数与有界邻接，不涉及三球热钟。群相依的常数允许相应变化。
