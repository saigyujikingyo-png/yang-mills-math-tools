# 连续两次真粗化中的局部试验

固定 [上一轮 SOURCE](../bulk-loop61/SOURCE.md) 的十月轨迹与群，要求 \(G\) 非平凡，\(g=\dim G\)。以下只在原层 \(N\) 使用 Wilson 密度。第 \(N-1\) 层始终按原核推送，不给它另配 Gibbs 律。目标是 [CAPACITY](CAPACITY.md) 的两步信息下界。该下界与 [上一轮 LOWER](../bulk-loop61/LOWER.md) 用相同的精度和体积幂，但新的证明不假定两步总尺度上的绝对预测场已是高斯。

## 1　同一历史和各层尺度

按 [SOURCE (215)–(217)](../bulk-loop61/SOURCE.md) 写真历史的最后两次粗化
\[
       U=U_N \ \longmapsto\ V=U_{N-1}
                        \ \longmapsto\ W=U_{N-2},\qquad
       V_b=n_b Q_b(U),\qquad W_e=m_e P_e(V).
\]
本式中的 \(Q,P\) 含原来的站点和键标签。给定输入先抽实际联合标签，再按该步给定预测后的真乘积噪声抽输出。第一步参数 \(L,J,H_1=(J+3)L,\ \beta=\beta_{N,p}(N)\)，第二步 \(L',K,H_2=(K+3)L',\ \beta'=\beta_{N,p}(N-1)\)。两层噪声密度分别为正比于 \(e^{-b_0\beta s_G}\) 和 \(e^{-b_0\beta' s_G}\)，\(b_0>0\) 为同一原惩罚系数，\(s_G(g)=|g-I|^2/2\)。记
\[
                     T=LL',\qquad \ell=\log(2+\beta),
\]
\(n_2\) 为 \(W\) 的周期，原周期为 \(n_2 T\)。在 \(N\to\infty\) 时有
\[
 \begin{gathered}
 K\to\infty,\quad K\le J\le K+1,\quad
   2^{K^2}\le L'\le L=o(\beta^{1/4}\ell^{-4}),\quad J\le C\sqrt\ell,\\
   T=o(\sqrt\beta\,\ell^{-8}),\qquad \beta'/\beta\longrightarrow1 .
 \end{gathered}                                                     \tag{309}
\]
前几项由 [十月 History 的单步进度及单调性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L93-L119) 及 (216)。对 \(\beta'\)，由 [同一 History 的 Transfer](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L224-L244) 和 driftSmall，
\(|\beta-\beta'|\le C_G\log L+J^{-2}\log L\)。
从这里起均用 \(K\) 记第二卷积次数，与第一步 \(J\) 同阶。

## 2　外墙与原条件切片

取足够大的固定 \(B\)，例如 \(B=1000\)，设
\[
         S=T\lceil B K\rceil,\qquad
         h=T\left\lceil D\sqrt{K/\log K}\right\rceil,\qquad
         w=\lfloor K^{17/48}\rfloor .
\]
\(D\) 为另一足够大的固定常数。外墙划分按 [LOWER §1](../bulk-loop61/LOWER.md)，每个内部原顶点盒为边长 \(S\) 的 \(D_b\)，相互 \(\ell^\infty\) 距离至少二。记 \({\cal W}\) 为两端均在所有内点以外的原边。给定墙后各盒涉及的原边，包括跨墙边，服从确切独立的条件律。总盒数
\[
              M\asymp n_2^4/K^4 .
\]
每盒中央半边长区域，在同一 \(h\) 间距坐标格上取 \(T\mathbb Z^4\) 中的中心 \(x_i\)，每轴可取连续 \(\lfloor S/(4h)\rfloor\) 个，每盒个数
\[
                    q\asymp K^2(\log K)^2 .                         \tag{310}
\]
以这些原点对应的输出格顶点为根，取各自的 \(\Lambda_w=\{0,\ldots,w\}^4\) 输出盒。每个输出键的整份预测和所有可能分支的读取范围在 \(V\) 上半宽至多 \(3H_2\)，其所需 \(Q\) 的原场范围再加 \(3H_1\)。故从根在原格的读取半宽至多 \(T(w+2)+3L H_2+3H_1\)，小于 \(S/8\) 最终成立。所有受检补丁、轴序插值、备选路径及相邻站均完整位于各自 \(D_b\) 内。两层所用标签的联合边缘以原先的站标签和条件键标签抽样给出，未使用不同目标点之间独立。只需对每盒读到的有限个噪声作估计，其数至多 \(\beta\) 的一个固定幂。

给定 \({\cal W}\)，按 [DIRICHLET §2](../bulk-loop61/DIRICHLET.md)、[WALL §2](../bulk-loop61/WALL.md) 选择严格 \(\alpha=C_0\ell^2/\sqrt\beta\) 小的外壳框架。无可行壳时该盒失败。取
\[
                  a=2C_*\alpha\log(2+S)\le C\ell^3/\sqrt\beta .
\]
内部框架固定外壳，切片中 \(U_e=e^{A_e}\)，\(A\in{\cal H}=\ker d_0^*\)，\(\max|A_e|<a\)。为免混淆，此式表示当前用于计算的原格代表。其余粗化按原等变核，在轴序闭路的范数上没有改动。切片坐标及外壳选择均取上一轮的 Borel 版本。称本盒有裕度，若填写进入切片且 \(\max|A_e|<a/2\)。由 (309)，\(S\ll\sqrt\beta\,\ell^{-21/4}\) 且 \(aS\log(2+S)=o(1)\)。故 (205)、(260)、(264) 给
\[
  \Pr\{\text{本盒无裕度}\}\le C e^{-c\ell^2},\qquad
  (1-o(1))\beta{\cal D}\le \nabla^2\Phi_\omega
                                   \le(1+o(1))\beta{\cal D}.         \tag{311}
\]
此处 \({\cal D}=d^*d|_{\cal H}\)，\(\Phi_\omega\) 仅指在**整个切片**中条件密度的负对数，包含原外边、穿墙边和行列式。第一个概率是按原外部边缘积分后的上端，第二个断言对每个可行外壳成立。

## 3　原噪声的小球限制和实际角度

以下分析计算中，可在每盒相关的各根噪声上，将第一、二层噪声分别条件限制在
\[
       |\log n_b|\le r_\beta,\qquad
       |\log m_e|\le r_\beta,\qquad r_\beta=\ell/\sqrt\beta .
\]
对未指明分支的输入也先按实际联合标签抽预测。对任一原输入，任一盒内这些限制带来的联合律总变差至多 \(C e^{-c\ell^2}\)，因为单键单位元坐标中价格有二次下界，固定邻域外有正下界，小球归一有 \(c\beta^{-g/2}\) 下界，再用相关键数为固定多项式。两层噪声均可在原抽样程序中先独立生成，第二层的标签在见到 \(V\) 之后仍按原律抽取。本文只对指定盒作这一比较，证明 [CAPACITY](CAPACITY.md) 时没有把所有原盒共同截断。

在原切片上，第一步受检预测按 [FRAME (218)](../bulk-loop61/FRAME.md) 处在最优分支且 \(|Q_b-I|\le C H_1 a\)。限制后的 \(n\) 使 \(V\) 在这一共同原规诱导的粗格代表中满足 \(|V_b-I|\le a_2=C(H_1 a+r_\beta)\)。因此第二步受检预测也在最优分支。记
\[
   d_1=H_1 a,\qquad d_2=H_2 a_2,\qquad
   d_1+r_\beta\le C d_2,\qquad
   d_2\le C K^2 T a \le C K^2\ell^{-5}\le C K^{-8}.                 \tag{312}
\]
常数中包括群及固定的 \(B,C_0,C_*\)。所有第二步受检键有 \(|P_e-I|\le C d_2\)。两层的相应标签均未进入实际值。此处对第一层框架只用了最朴素上端，未把第二层输入误当成独立 Wilson 小场。尤其 (312) 没有给 \(\sqrt\beta\,d_2^2=o(1)\)，下面只在方向导数和小噪声比较中用它。
