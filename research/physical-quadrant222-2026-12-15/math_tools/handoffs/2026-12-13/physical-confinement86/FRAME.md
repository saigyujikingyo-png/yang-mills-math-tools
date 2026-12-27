# 用单宽 Wilson 盒构造缓变的中心对数

这里转到紧**连通**单群 \(G\) 的真实 Wilson 律。固定一个中心元 \(h\)。本页在任意空间片上构造一个附带独立高斯随机数的李代数场 \(X_x\)，其值均满足 \(\exp X_x=h\)。在大裸参数、给定长度的原周期上，
\[
 \boxed{\quad
    |X_x|\le C_h,\qquad
    \mathbf E|X_x-\operatorname{Ad}_{U_{xy}}X_y|^2
        \le C_h\left(m^{-2}+\frac m\beta\right)
      \quad(x,y\text{ 空间相邻}).\quad}                            \tag{59}
\]
空间三周期各至少 \(2m+5\)，时间周期 \(n\ge\max(3,\log\beta)\)。\(m\) 为任意正整数。期望同时积分原普通律和独立数。\(X\) 只读一张片的原空间边，不读时间边。这点在[中心缝的比较](SMOOTH.md)中用于保持原 Haar 积分。

## 1　单面价的统一上端

记 \(V_s\) 为空间格点数，\(V=nV_s\)，\(D=\dim G\)。对概率 Haar 的原未减配分有
\[
  \log Z(\beta)\ge-\tfrac D2(3V+1)\log\beta-CV,\qquad
  \log Z(\beta/2)\le-\tfrac D2\,3(V-V_s)\log\beta+CV .
\]
首式将生成树的 \(V-1\) 条边规变为一，余边在乘积 Haar 下仍独立，在各自 \(O(\beta^{-1/2})\) 小球中积分。末式只保留 \(n-1\) 层时间电面，固定时间边后从开链一端逐片积分，各面给
\(z_{\beta/2}\le C\beta^{-D/2}\)。这里单位以外面价严格正，单位附近与平方距离等价。用 \(\log Z\) 在裸参数上的凸性及 \(n\ge\log\beta\)，有
\[
       \mathbf E\sum_p s(U_p)\le \frac{2}{\beta}
                [\log Z(\beta/2)-\log Z(\beta)]\le C V/\beta .
\]
各取向的面各有 \(V\) 张，平移不变、逐面非负，故每张面 \(\mathbf E q(U_p)^2\le C/\beta\)。这个证明不假设调节裸参数仍产生同一历史，只是在给定格子作积分比较。

## 2　单宽长方环只有一次长度损失

令 \(W_l\) 是长 \(l\)、宽 1 的任意轴平行长方环，长边所在周期为 \(n'\)，\(1\le l<n'\)。则在同一普通律
\[
                         \mathbf E q(U_{W_l})^2\le C l/\beta .      \tag{60}
\]
用长边方向作时间。普通转移为 \(T\)。加一对相邻的静态源，取矩阵 Hilbert 空间 \(\operatorname{End}(\mathbb C^r)\) 的归一 Hilbert–Schmidt 内积，\(r\) 为原矩阵阶。一步权中把时间规变 \(g\) 增加酉作用
\(M\mapsto g_x M g_y^{-1}\)，\(x,y\) 为短边两端。所得 \(T_{\rm ext}\) 是半正定算子。确实，普通磁乘子和逐边电卷积均与空间规变对易，把 Gauss 平均换为张量上此联合表示的 Haar 平均，仍是正交投影。取 \(J f(U)=f(U)U_{xy}\)，是等距映射。按一步核展开
\[
   w_l= \mathbf E\, r^{-1}\Re\operatorname{Tr}(U_{W_l})
       =\frac{\operatorname{Tr}(J^*T_{\rm ext}^l J T^{n'-l})}
                    {\operatorname{Tr}T^{n'}} .
\]
两端短边来自 \(J,J^*\)，两条长边来自时间规变连乘。约定反向时只改变环的取逆。由两个本征基展开，右边是非负系数的两个谱幂乘积之和，随 \(l\) 对数凸，\(w_0=1\)。故 \(w_l\ge w_1^l\ge1-C l/\beta\)，得 (60)。同样可先固定一根长边上的几何基点再按轴旋转，无须短边或其余周期趋于无穷。

## 3　三维空间的随机平均

在每个空间点 \(v\) 取独立的标准实高斯 \(\xi_v\in\mathfrak g\)，用固定不变内积。在坐标半径 \(m\) 内取帽函数
\[
  k(u)=c_m\prod_{j=1}^3 (1-|u_j|/m)_+,\qquad
       \sum_{u\in\mathbb Z^3} k(u)^2=1 .
\]
其一格差平方和至多 \(C/m^2\)，由逐坐标斜率 \(1/m\) 和 \(c_m^2\asymp m^{-3}\) 得到。令 \(P(x,v)\) 依次沿 1、2、3 方向从 \(x\) 走到 \(v\) 的最短坐标路，定义
\[
               Y_x=\sum_v k(v-x)\operatorname{Ad}_{U_{P(x,v)}}\xi_v .
\]
给定原片，每个 \(Y_x\) 都是标准实高斯，任意两个联合高斯。对 \(y=x+\hat i\)，两份读同一 \(\xi_v\) 的路 \(P(x,v)\)、\(xy\,P(y,v)\) 相比，差环可以拆成至多两个单宽长方环的共轭积。逐次将第一步 \(i\) 穿过排在它以前的坐标段，最后同方向的多余步抵消即可。各段长度至多 \(m+1\)。所有需要的位移可在通用覆盖上统一选取。用高斯二矩、帽函数的一格差、(60) 及
\(\|\operatorname{Ad}_v-I\|\le C q(v)\)，得
\[
       \mathbf E |Y_x-\operatorname{Ad}_{U_{xy}}Y_y|^2
                            \le C(m^{-2}+m/\beta).                 \tag{61}
\]
各锚点的随机数独立，但对 Wilson 边之间没有作独立假设。

## 4　投到同一个伴随轨道

取极大环面和开 Weyl 室。选环面李代数中的 \(X_0\) 满足 \(\exp X_0=h\)。在正则元
\(Y=\operatorname{Ad}_g H\) 上，\(H\) 取该室内，置
\[
                      P_h(Y)=\operatorname{Ad}_g X_0 .
\]
因正则元的中心化子是极大环面，定义唯一且伴随等变。非正则集零测，任意补为取 \(X_0\)。这是把李代数投到固定轨道，不要求给整个规范场选连续规。所用极大环面和根分解可参看 [Compact Lie groups and their representations](https://www.atmschools.org/sites/default/files/Lectures_on_Compact_Lie_groups_and_their_representations_final.pdf#page=48)。下面给出所需的平方可积估算。

令 \(\delta(Y)\) 为 \(\operatorname{ad}Y\) 的奇异值从小到大列出、略去秩数 \(\operatorname{rank}G\) 个必为零的项后第一个值。它为 Lipschitz，正则处等于最小绝对根值。沿轨道的切向量由 \([Z,Y]\) 映到 \([Z,P_h(Y)]\)，沿环面切向导数为零。故 \(\|dP_h(Y)\|\le C_h/\delta(Y)\)。若 \(|Y'-Y|\le c\delta(Y)\)，沿直线积分，若更大则直接用轨道有界，均有
\[
             |P_h(Y')-P_h(Y)|\le C_h |Y'-Y|/\delta(Y).
\]
对标准高斯 \(Y\)，\(\mathbf E (1+|Y|^2)/\delta(Y)^2<\infty\)。确实，在 \(G/T\) 与该室的坐标上，轨道微分在每个实根二平面的雅可比为 \(|\alpha(H)|^2\)，总体积因子为所有正根的这些因子之积。除以最小根值平方至多为每次略掉一个因子的多项式之和，高斯积分有限。

若 \(Y,Y'\) 在给定原片后联合标准高斯，令 \(\nu=\mathbf E_\xi |Y'-Y|^2\)。高斯回归给
\[
      \mathbf E_\xi(|Y'-Y|^2\mid Y)\le \nu(1+|Y|^2).
\]
因为回归矩阵的 Hilbert–Schmidt 范数平方和条件协方差迹之和恰为 \(\nu\)。取 \(Y=Y_x,\ Y'=\operatorname{Ad}_{U_{xy}}Y_y\)，得投影后的条件二矩至多 \(C_h\nu\)。再对原场积分并用 (61)，\(X_x=P_h(Y_x)\) 满足 (59)。若有非平凡分支对李代数的外自同构，此轨道选择未必等变，本页只在连通群使用。
