# 同一电缝上的自适应全片观测

这条有限格估计不要求不同空间源有分离的支架。不需要把观测写成低次多项式或先给它逐场梯度上界。顺序高斯的等分式由主控和工具侧独立得到。这里给出按观测结果改变方向的版本，并记录可以从它读出的真实后验量。

## 1　哪两个端点

普通完整 Wilson 热圆，每步原转移用 [LINEAR](LINEAR.md) 的 \(T_0=PTP\)。把每根真实时间链接拆成两个相乘的 Haar 变量，条件于乘积时对第一个用独立 Haar。真实原场和附加的半键称为 \(\Omega\)。每步用两半键将空间层运到共同的缝框架，得到 \(X_j,X'_j\)。故这一缝的电核为
\[
      K(X_j,X'_j)=\exp(\beta X_j\cdot X'_j),\qquad
      S_j=X_j+X'_j,\quad D_j=X_j-X'_j.
\]
这里吸收了固定常数，内积和实环境坐标同 [LINEAR](LINEAR.md)。各步框架中的同名空间边可以不同。带有方向的信息也须在这一共同框架中读。取任意辅助标签 \(Y\)，可由原场生成。若使用半键来生成标签，就将半键也计入 \(I=I(Y;\Omega)\)。以下附加的高斯信息在生成 \(Y\) 后才开始读取。

## 2　自适应分拆

在每个 \(j\) 分别选有限个实矩阵 \(B_{ji}\)，行数可不同。为简化暂略 \(j\)。允许矩阵是固定标签值 \(y\) 与**本缝**此前记录 \(Z_{<i}\) 的任意可测函数。唯一的矩阵限制是
\[
           Q_i=B_i^*B_i,\qquad \sum_i Q_i=\beta I_{\rm env}            \tag{16}
\]
对每条历史成立。可以最后另加一次不计读数的补齐。各 \(Q_i\) 不必对易。给真实端点及标签，按次序抽
\[
                   Z_i=B_i S+\xi_i,\qquad \xi_i\sim N(0,I)
\]
且新噪声独立。对这条协议及真实原场有
\[
  \boxed{\qquad
     \frac12\sum_{j,i} E\left|
                B_{ji}\,E[D_j\mid Y,Z_{j,<i}]\right|^2\le I .
        \qquad}                                                    \tag{17}
\]
同一读数既按标签也按记录自适应。只读同一步此前的记录，不能把别的电缝的高斯结果当成本步免费信息。先把策略固定成对所有标签都有定义的函数，再用 (17)。

**证明。** 在一份固定 \(y\) 上令 \(Z_i\) 的参考测度为独立标准高斯。设
\[
 V_X(Z)=\prod_i\exp\{\langle B_i X,Z_i\rangle-|B_iX|^2/2\}.
\]
由 (16)，\(V_X V_{X'}/K(X,X')\) 正好是上述顺序观测的归一密度。给定可预测实向量 \(u_i=u_i(y,Z_{<i})\)，取
\[
  A_X=V_X\exp\sum_i\left(\langle B_iX,u_i\rangle
                          -\langle Z_i,u_i\rangle/2-|u_i|^2/4\right),
  \qquad A'_X=A_X\big|_{u\mapsto-u}.
\]
改变 \(u\) 的符号时，实际读数和整个 \(B\) 的选取规则保持原样。同侧 \(A_X A_{X'}/(V_X V_{X'})\) 在真实顺序观测下为
\(\prod_i \exp(-\langle \xi_i,u_i\rangle-|u_i|^2/2)\)。逐次积分给一。另一侧同理，故两个同侧的 Gram 核都与 \(K\) **精确相同**。异侧则有
\[
           A_X A'_{X'}/(V_X V_{X'})
                =\exp\sum_i\left(\langle B_iD,u_i\rangle-|u_i|^2/2\right).
\]
恢复两侧的磁权及两个独立半键的 Gauss 平均，同侧算子都给 \(T_0\)。异侧核在 Schatten \(L\) 范数下至多 \((\operatorname{Tr}T_0^L)^{1/L}\)。将一圈相乘取迹，得到固定 \(y\) 的原场指数矩
\[
      E_{\mu(d\Omega)\mathsf P_y(dZ\mid\Omega)}
             \exp\sum_{j,i}\left(\langle B_{ji}D_j,u_{ji}\rangle
                                          -|u_{ji}|^2/2\right)\le1.   \tag{18}
\]
\(\mathsf P_y\) 是依该标签值选的顺序协议。改在给定 \(Y=y\) 的原后验下保留**同一个**协议，故两律的相对熵就是原后验相对原场的熵。熵变分后优化 \(u_{ji}=B_{ji}E[D_j\mid y,Z_{j,<i}]\)，按标签积分即得 (17)。每个固定有限格优化向量有界。若不作半键平均，沿开弧可按 (1) 另付迹比，不能把这两种框架的读数随意互换。

## 3　记录的充分统计与连续平均

给定固定 \(y\)，有
\[
          Z_*=\beta^{-1}\sum_i B_i^* Z_i,\qquad
          \mathcal L(Z_*\mid X,X',y)=N(S,I_{\rm env}/\beta).
\]
事实上对任意 \(v\)，\(\exp(\sum_i\langle B_i v,\xi_i\rangle-
\sum_i|B_i v|^2/2)\) 的均值为一，补偿项为确定数。整个顺序观测似然只经 \(Z_*\) 读取 \(S\)。等强度全片分拆，取 \(B_i=\sqrt{\beta/n}\,I_{\rm env}\)。第 \(i\) 次以前的充分统计为 \(S+\xi/\sqrt{\beta t}\)，\(t=(i-1)/n\)，\(t=0\) 时没有本缝信息。于是
\[
 \boxed{\quad
       \frac\beta2\sum_j\int_0^1
       E\left|E[D_j\mid Y,S_j+\xi/\sqrt{\beta t}]\right|^2\,dt\le I .
       \quad}                                                       \tag{19}
\]
高强度可按独立加噪模拟任一低强度，故被积函数非减且有界，左端 Riemann 和足够。未用连续随机微分方程。固定 \(t<1\) 时另有直接下端，即 (19) 的积分至少为 \((1-t)\) 乘该点的值。这个损失不应在 \(t=1\) 直接去掉。

(16) 还允许先把某个外部子空间全部揭示，再在正交补上一次性计分。例如对确定正交分解 \(\bigoplus_i H_i\) 与其投影 \(P_i\)，按任意顺序有
\[
 \frac\beta2\sum_{j,i} E\left|
 E[P_iD_j\mid Y,\ (P_l Z_{j,*})_{l<i}]\right|^2\le I .                \tag{20}
\]
这个式子使用的是**整份**方差 \(1/\beta\) 的先前坐标，读数在这些坐标上不必具有任何有限导数阶。
