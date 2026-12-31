# 第 257 轮补证　用多副本的开链给整个外段计费

2026-12-28。式号 NCC。[SIH 真矩形](../physical-stitch257/README.md) · [SLW 两半](../physical-sidelaw256/README.md) · [NCK 主文](README.md) · [有限检查](check.py) · [标量核验](Audit.lean)

本页将 SIH11a 的系数十七换为二，并给任意换底概率的相对熵式。用到同一组墙、横反射和真实补弧。**副本数先在固定格、给定墙处送到无穷**，不需要任何关于趋细的闭合边估计。

## 1　结论

沿 [SIH1–7](../physical-stitch257/README.md)。给 \(0<v<2\)、\(\ell>0\)，在普通四维基本 \(SU(2)\) Wilson 圆 \((t,x,y,z)=(2v,2\ell,8,32)\) 上取宽 \(v\)、横宽 \(\ell\) 的矩形，记该边缘为 \(\mu\)。给两侧在**整段**上的墙 \(w\)，取任一预定子段 \(I=[s,t]\) 至少一格。令 \(A,B\) 为子段外的完整前段和后段，各含其相接私片 \(x=x(A),y=y(B)\)。所有这些变量均只读一个横半。给 \(w\) 后的 \((A,B)\) 真律记 \(p\)，略去 \(w\)。令
\[
  j=\log\frac{dp}{dp_A\,dp_B},\qquad
  i=\log\frac{dp_{xy}}{dp_x\,dp_y}.
\]
整片时间热核 \(T_u\) 归首， \(Z_u=\operatorname{Tr}T_u\)。取 \(0<h<v\)，可取 \(h=v\)。置
\[
  f(U)=\sqrt{T_h(U,U)/Z_h},\qquad
  H=Z_h/Z_{2v},\qquad
  L=\frac{Z_{2v}f(U)f(V)}{T_v(V,U)},\qquad
  C_w=H E_{\widehat\mu}(L\mid w).                                   \tag{NCC1}
\]
\(U,V\) 是 \(0,v\) 两头整片，\(\widehat\mu\) 为矩形时间段两横半都保留的真律。正谱 Cauchy 给 \(HL\ge1\)，\(\int C_w\,d\mu(w)\le H\) 由 SIH5。对几乎每个 \(w\)，任意 \(\nu\ll p\) 有
\[
 \boxed{\quad I_\nu(A:B)\le 2I_\nu(x:y)+2D(\nu\|p)+\log C_w .\quad}   \tag{NCC2}
\]
还可保留一项非负亏量，见 NCC10。尤其
\[
 \begin{split}
 I_\mu(A:B\mid w)&\le2I_\mu(x:y\mid w)+\log H,\\
 E_\mu\exp((j-2i)/5)&\le H^{1/5},\qquad E_\mu e^{i-j}\le 1.            \tag{NCC3}
 \end{split}
\]
第一行的条件信息已对墙平均。任一固定正形状由普通全尾 S1 有界支的短迹上端给统一常数。子段宽不用固定正物理下界，格内预定即可。其余限序、时间键及四角分面与 SIH 相同。

## 2　同一墙底上的二次界

取 \(n\ge2\) 份样本，给 \(w\) 后独立。令 \(S\) 把第 \(i\) 段的前场接到第 \(i+1\) 段的后场，下标模 \(n\)，写
\[
 R=\prod_{i=1}^n\frac{K_I(x_i,y_{i+1})}{K_I(x_i,y_i)} .
\]
\(K_I\) 为子段真开核。置 \(r_w\) 为单份 \(\widehat\mu(\cdot\mid w)\) 以 \(L/E_{\widehat\mu}(L\mid w)\) 改权后在 \((A,B)\) 的边缘。对于所有非负有界 \(F\)，
\[
   \boxed{\quad
    \left(\int R\,F\circ S\,dp^{\otimes n}\right)^2
          \le C_w^n \int F^2\,dr_w^{\otimes n}.
    \quad}                                                          \tag{NCC4}
\]
固定格积分可先截断。证明跟踪各份分母如下。

* 给 \(w\) 之后，先将各副本扩至两个横半。再给每一份自己绕满时间的两堵整墙，两个横半条件独立同律。故左端不超过给 \(w\) 的右半 \(R\,F\circ S\) 与左半同样量的交乘期望。用同一置换，左半先按横反射对齐。不能直接把两半在 \(w\) 下当作独立。
* 回到给 \(w\) 的联合律再同时重接。逐份积分子段，分母约去两只横半各自 \(K_I(x_i,y_i)\)，两只分子接上第 \(i+1\) 份的完整后段。将后段按同一循环换名。补弧的真核变成某一排列的 \(T_v(V_{\pi(i)},U_i)\)。端点交线共用，始终付 \(p_{\rm wall}(w)^n\) 这一个原分母，不重抽 \(w\)。所以新积分以原 \(n\) 份联合律为底，乘子至多
\[
    \prod_i\frac{Z_h f(V_{\pi(i)})f(U_i)}{T_v(V_i,U_i)}
                   =H^n\prod_i L_i.                                \tag{NCC5}
\]
* 归一这份新上端。它只是一份按 \(L\) 倾斜的单副本条件律的 \(n\) 次乘积乘 \(C_w^n\)。按横镜两半仍同边缘，对 \(F\) 与其横镜像作一次 Cauchy 即得 NCC4。没有把 \(L\) 在改权前换成条件均值，也不用假定它有体积无关的上确界。

### 2.1　任意输入的熵式

记 \(\Pi\) 为任意输入，\(\Pi'=S_*\Pi\)。把 \(F=e^{G/2}\) 代入 NCC4，在左边用熵变分下界，右边按 \(G\) 取上确界，得
\[
 D(\Pi'\| r_w^{\otimes n})\le
             2D(\Pi\|p^{\otimes n})-2E_\Pi\log R+n\log C_w .        \tag{NCC6}
\]
有限格 \(K_I>0\) 有界且有正下界，常数可随格变化。这里只积分 \(\log R\)。具体在 NCC4 两边取对数，左边至少为
\(E_{\Pi'}G+2E_\Pi\log R-2D(\Pi\|p^{\otimes n})\)，所以换名后的密度是和 \(r_w^{\otimes n}\) 作比较。

## 3　把 \(2n-1\) 个端点配对都放在同一律上

给 \(\nu\) 有限相对熵，写 \(q=\nu_{xy}\)，记
\[
        \bar\nu(dA,dB)=q(dx,dy)\,\nu(dA\mid x)\nu(dB\mid y) .
\]
在同一墙下生成如下输入 \(\Pi\)。

1. 依次抽 \(y_1,x_1,y_2,x_2,\ldots,y_n,x_n\)。第一点按 \(q_y\)，随后交替用 \(q(dx\mid y),q(dy\mid x)\)。每一对相邻点按 \(x,y\) 排好都恰为 \(q\)。
2. 给这些点，将每个对角对 \((x_i,y_i)\) 补成 \(A_i,B_i\)，按 \(\nu(dA,dB\mid x_i,y_i)\) 独立补。每一原对服从 \(\nu\)。每个 \((A_i,B_{i+1})\) 在 \(i<n\) 时服从 \(\bar\nu\)。

相对 \(\nu^{\otimes n}\) 的密度为 \(n-1\) 份 \(dq/d(q_x q_y)\) 在 \((x_i,y_{i+1})\) 的乘积。因此
\[
 \begin{split}
 D(\Pi\|p^{\otimes n})&=nD(\nu\|p)+(n-1)I_\nu(x:y),\\
 |E_\Pi\log R|&\le\operatorname{osc}(\log K_I).                       \tag{NCC7}
 \end{split}
\]
第二式逐个消去 \(n-1\) 份相同的期望，最后一条边不要求服从 \(q\)。

为计算左端，以 \(b=\nu_A\otimes\nu_B\) 为共同乘积底，它的 \(n\) 次乘积在 \(S\) 下不变。因而
\[
 \begin{split}
 D(\Pi'\|b^{\otimes n})&=nI_\nu(A:B)+(n-1)I_\nu(x:y),\\
 E_{\bar\nu}\log(db/dr_w)&=D(\bar\nu\|r_w)-I_\nu(x:y).
                                                                    \tag{NCC8}
 \end{split}
\]
这里 \(D(\bar\nu\|b)=I_\nu(x:y)\) 用到两只端点分别是两外段的函数。末边 \((A_n,B_1)\) 的联合律记 \(\eta\)。边缘仍为 \(\nu_A,\nu_B\)，其互信息至多 \(I_\nu(x:y)\)，因为在第一份与其余份之间只用通道 \(x_1\to y_2\)。所以
\(E_\eta\log(db/dr_w)=D(\eta\|r_w)-D(\eta\|b)\ge-I_\nu(x:y)\)。
有限格正密度上下有界，\(D(\nu\|p)<\infty\) 使上述边缘熵和互信息都有限。加回各边得
\[
 D(\Pi'\|r_w^{\otimes n})
   \ge n I_\nu(A:B)+(n-1)D(\bar\nu\|r_w)-I_\nu(x:y).                 \tag{NCC9}
\]
联用 NCC6–9，先在固定格和给定墙处除以 \(n\) 再送 \(n\to\infty\)，得到
\[
    \boxed{\quad
    I_\nu(A:B)+D(\bar\nu\|r_w)
       \le 2D(\nu\|p)+2I_\nu(x:y)+\log C_w .
      \quad}                                                        \tag{NCC10}
\]
如果倒置换方向，只须反向生成开链。这里没有给多副本的相容极限或混合时间加条件。所有副本只用于证明，NCC10 已经是每一有限格的单副本不等式。

## 4　指数尾和列律

写 \(d_J=D(\nu_J\|p_J)\)，\(d=d_{AB}\)。展开对数得到
\[
 E_\nu(j-2i)
 = I_\nu(A:B)-2I_\nu(x:y)-d+d_A+d_B
              +2d_{xy}-2d_x-2d_y
 \le\log C_w+5d .                                                   \tag{NCC11}
\]
最后用 NCC10 并以数据加工分别放大 \(d_A,d_B,d_{xy}\)。给墙对 \(\nu\) 作 Gibbs 变分得到 \(E_p e^{(j-2i)/5}\le C_w^{1/5}\)。再积墙用凹性。反向的 \(E_p e^{i-j}=1\) 是严格正密度下先乘回两外段的乘积再投到两端。取 \(\nu=p\) 及 \(E\log C_w\le\log H\) 完成 NCC3。

由 SIH1 的原列律 \(\alpha\triangleleft\mu\)，各投影的 \(\log(d\alpha/d\mu)\) 在单份 \(\alpha\) 样本上两尾紧。因此对每一列
\[
         i_\alpha-O_\alpha(1)\le j_\alpha
                 \le 2 i_\alpha + O_\alpha(1).                     \tag{NCC12}
\]
对预定 \(I\) 的任意序列成立。这里 \(O_\alpha(1)\) 指依概率紧。不能据此把 NCC3 的期望式直接转为 \(\alpha\) 期望。也没有对一张样本事后择取最坏子段作均匀并界。

**二副本即可改进低分常数。** 在 SIH8 的同底、同报告下，任一次概率密度 \(P\) 与换名 \(S\)，令 \(R(SY)R(Y)=1\)，有
\[
 \int \min(1,R)\,dP \ \ge\ \tfrac12\int\min(dP,dS_*P).
                                                                    \tag{NCC13}
\]
把同一积分换名再平均即可。于是 SIH10 及 SIH11b 对低分事件的下端都可改为 \(\tfrac12 e^{-2M}\mu(A)^4\)，只用给墙的两个独立真端对及二次 Cauchy。用相应的 \(i_\alpha\) 也适用于 \(\alpha\)。若另一票是一般不同的 \(Q\)，不可用 NCC13 直接换掉 SIH9。

## 5　保留换底余项时的两条加强

写 \(e=E_{\widehat\mu}(L\mid w)\)、\(s=E_{\widehat\mu}(L^2\mid w)\)。上面 \(s\) 作端点时，此处另用作条件二矩。于是 \(\int(dr_w/dp)^2dp\le s/e^2\)，并且
\[
  E s=Z_{2v},\qquad
  2D(\bar\nu\|r_w)\ge D(\bar\nu\|p)-\log(s/e^2).                    \tag{NCC14}
\]
第一式以 \(T_v(U,V)^2/Z_{2v}\) 积两端后两只 \(f^2\) 各积分为一。第二式将 \(2\log(dr_w/dp)\) 对 \(\bar\nu,p\) 用熵变分。因 \(\bar\nu\) 保持 \(A,B,xy\) 三个边缘，\(D(\bar\nu\|p)\ge\max(d_A,d_B,d_{xy})\)。在 NCC11 代回 NCC10 的余项，
\[
 \begin{split}
 E_\nu(j-2i)&\le\log(H\sqrt s)+\tfrac92 d,\\
 E_\mu \exp(2(j-2i)/9)&\le(H\sqrt{Z_{2v}})^{2/9}.                  \tag{NCC15}
 \end{split}
\]
指数较大，热迹常数也较大，与 NCC3 可择优使用。

对 NCC13，设 \(\rho=P\wedge S_*P\)、\(d_0=\|\rho\|_1\)，\(m\ge\int R\,dP\)，\(m>0\)。将 \(R\) 换名为 \(1/R\)，则 \(M=(R+1/R)/2\) 在 \(\rho\) 下积分不超过 \(m\)。对凸递减函数 \(t-\sqrt{t^2-1}\) 用 Jensen，得
\[
 \int\min(1,R)\,dP
   \ \ge\ \tfrac12(d_0+m-\sqrt{m^2-d_0^2})
   \ \ge\ d_0/2+d_0^2/(4m).                                        \tag{NCC16}
\]
这里 \(0\le d_0\le m\)，零质量单列。SIH10、11b 的普通圆可取 \(m=H\)，用对应的低分事件下端代入 \(d_0\)。对单列只知渐近绝对连续时，仍可用 NCC13，不能据此转移一阶矩。

[复算](check.py) 涵盖 252 组长度二、三、四的循环表，共枚举 1,308,672 个配置，另核 1,440 份换底概率和 2,401 对低分换名参数。连续条件律、相对熵变分及 NCC14–16 的加强留在正文，未把标量核验算作完整证明。
