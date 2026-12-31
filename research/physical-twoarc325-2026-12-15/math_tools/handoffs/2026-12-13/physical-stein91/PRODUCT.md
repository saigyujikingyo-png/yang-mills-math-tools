# 只在正比例的距离上取得相对改进，允许跳过其余距离

本页加强 [BANDS](BANDS.md)。锚片也变为噪声带，只留下三个可互换位置的真实报告。各时距的改进相乘。各次检查不用证明任何一个互信息已经指数小，并可整段缺测。第 3 节给一个**相对量**的物理判据。进一步只比较两边各自对共同锚的一条边所作的预测，见 [PREDICT](PREDICT.md)。

## 1　原圆局部的不等式

沿用 [RIBBON (67)–(69)](RIBBON.md)，\(m=2n,\ s=m\tau,\ U=X_0,\ n\ge3\)。记
\[
 \begin{split}
 I_k &=I(U:X_k,X_{k+1}),\\
 \Delta_i &= A_i-A_{i+1}-A_{m-1}
               = I(U:X_i\mid X_{i+1})\quad (1\le i\le m-2),\\
 \Lambda_k &= I(U:X_k\mid X_{k+1})+I(U:X_{k+1}\mid X_k)
               =\Delta_k+\Delta_{m-k-1}.
 \end{split}
\]
这里的 \(\Delta_i\) 是条件信息，与支撑相隙 \(\Delta_\xi\) 区分。由 (68) 与离散凸性，\(\Delta_i\) 非负非增，且
\(\mathcal D_k(r)=(1-r)I_k-\Lambda_k\)。给 \(1\le k<n\) 任取 \(r_k\in(0,1]\)，令
\[
 w_k=\prod_{k<j<n}r_j,\qquad w_0=\prod_{1\le j<n}r_j .
\]
则
\[
      S_s\le w_0 S_\tau+\sum_{k=1}^{n-1} w_k\mathcal D_k(r_k).    \tag{89}
\]
确实，(68) 中前进项加权后只留 \(A_n-w_0 A_1\)。返回项在 \(A_n\) 上有 \(-r_{n-1}\)，在 \(A_{m-1}\) 上有 \(w_1\)，其余按 \(A_{m-k}\) 有
\(w_k-r_{k-1}w_{k-1}=w_k(1-r_{k-1}r_k)\ge0,\ 2\le k<n\)。
再用 \(\sum w_k(1-r_k)=1-w_0\) 即得 (89)。没有把跨越对径的反向变化算成损失。

在 \(0,k\tau,(k+1)\tau\) 放 \(B,C,D\) 三份独立生成的本地带报告，整份原输入锥位于各中心的 \(\pm h\) 内，\(2\le k<n,\ h\le\tau/4\)，时距均按整格取。不同 \(k\) 的三带可分别生成。要求
\[
   I(U:X_k)\le I(B:C)+\varepsilon,\qquad
   I(U:X_{k+1})\le I(B:D)+\varepsilon,\qquad
   \varepsilon\le\alpha E_s+\alpha' S_s+\varepsilon_0.           \tag{90}
\]
原空间取 \(\tau\ge2\) 偶整数、\(4\le s\le R\)，按 [SUCCESS (25)](SUCCESS.md) 做两次壳插值，即得 \(\alpha\le e^{-c b_K},\ \alpha'=0,\ \varepsilon_0\le C V e^{-c' b_K^2}\)，\(V=R^3\)。第一次直接以 \(U\) 为远锚替换 \(X_k\)。第二次以 \(C\) 为远锚替换 \(U\)。因 \(C\) 的全原输入锥与其独立噪声在允许的远处，(Q6) 链式估计对该锚逐字成立。对 \(D\) 相同。可以事先独立生成各处的种子。不同带间不重新共享一份隐藏种子。同理 [RECTANGULAR (33)](RECTANGULAR.md) 给固定辅助空间上含 \(\alpha'\) 的版本。若只换目标而保留 \(B=U\)，则用 [BANDS (75)](BANDS.md) 即可。

令 \(\widehat I_k=I(B:C,D)\)，\(\widehat\Lambda_k=I(B:C\mid D)+I(B:D\mid C)\)，
\(\widehat{\mathcal D}_k(q)=(1-q)\widehat I_k-\widehat\Lambda_k\)。两个带区间的外原片是足够的上端。具体地，取 \(B\) 的两外端与包住 \(C,D\) 的两外端，按四段核积分，得
\[
 \begin{split}
 \widehat I_k\le S_s&+H(k\tau-2h)+H((m-k-1)\tau-2h)\\
                    &-H(s-2h)-H(s-\tau-2h),\\
 \widehat I_k-I_k&\le\frac{4h}{\tau}(\Delta_{k-1}+A_{m-1}).
                                                                    \tag{91}
 \end{split}
\]
\(H(v)=h_{\rm thermal}(v)-S_s\)。第一行只用开段的条件独立。第二行先丢掉 \(-H(s-2h)\le0\)，另一负项至多 \(-A_{m-1}\)。两个正项相对原位置的增加至多 \(2h/\tau\) 乘各自的前一个整 \(\tau\) 差分。较早的正项有较大差分，故得此界。\(h=0\) 时直接用原片数据处理。再用 \(A_{m-1}\le I_k\) 及 [THERMAL (1)](THERMAL.md)，后者给
\[
              E_s\le I_k/\tau+a\sup_{[s,s+2a]} S'' .
\]
这里利用 \(k\le n-1\)，离对径至少一整 \(\tau\)。

## 2　误差只沿相邻一步支付

任取 \(0<\rho<1,\ 0<\lambda<1\)，使 \(8h/\tau\le\lambda\rho\)。记
\[
    b_* =8h/\tau+2\alpha/\tau+2\alpha',\qquad
    e_* =2\varepsilon_0+2\alpha a\sup_{[s,s+2a]}S'' .
\]
给每个 \(2\le k<n\) 任意 \(q_k\in[0,1]\)。取
\[
       r_k=\min\{1,\max\{\rho,\ q_k+\lambda(1-q_k)+b_*\}\},
       \qquad r_1=1,\qquad \mathcal A=\{k:r_k<1\}.
\]
允许额外把任何 \(r_k\) 改为一并删去该项。重算 \(w_k\) 后有
\[
 \boxed{\displaystyle
   S_s\le w_0 S_\tau+(1-\lambda)
          \sum_{k\in\mathcal A} w_k[\widehat{\mathcal D}_k(q_k)+e_*] .}
                                                                    \tag{92}
\]
若 \(h=0,\alpha=\alpha'=0\)，也可令 \(\lambda=0\)。

证明。对于入选的 \(k\)，由 (90)、(91) 及 \(1+q_k\le2\)，
\[
     \mathcal D_k(q_k)\le
       \widehat{\mathcal D}_k(q_k)+e_*+
                     (8h/\tau)\Delta_{k-1}+b_* I_k .
\]
将左侧拆回所需的参数，
\[
 \mathcal D_k(r_k)=(1-\lambda)\mathcal D_k(q_k)
    +[1-r_k-(1-\lambda)(1-q_k)]I_k-\lambda\Lambda_k .
\]
中间的系数至多 \(-b_*\)。末项至多 \(-\lambda\Delta_k\)。即使该项**未入选**，仍有
\(\mathcal D_k(1)=-\Lambda_k\le-\lambda\Delta_k\)，包括 \(k=1\)。所以以 (89) 的权重相加，所有 \(\Delta_{k-1}\) 费用可用前一个位置抵消，因为
\(w_k\,8h/\tau\le\lambda w_{k-1}\)。这就证明了 (92)。关键是把壳宽带来的费用乘在真实的前一步条件信息上，未按面积主项另算一次。

## 3　三份真实报告的相对量

令
\[
     t_k=
     \begin{cases}
       \min(1,\widehat\Lambda_k/\widehat I_k),&\widehat I_k>0,\\
       1,&\widehat I_k=0 .
     \end{cases}                                                 \tag{93}
\]
也可任取较小的非负下端。选 \(q_k=1-t_k\) 就有 \(\widehat{\mathcal D}_k(q_k)\le0\)。这些数按**总体律**确定，包括下文对随机位置和噪声的平均，不允许按同一个待评估样本的隐藏答数事后决定权重。

原空间取 \(s=2n\tau\) 及首个足够高的 \(K\) 使 \(b_K\ge\sqrt s\log(2+s)\)。如前 \(M/V=e^{o(s)}\)。对任意 \(L>0\)，定义
\[
 g_L=\limsup_{n\to\infty}\limsup_R\limsup_N
        \frac1{2n\tau}\sum_{k=2}^{n-1}
                   \min\{L,-\log(1-t_k)\}.
\]
其中 \(-\log0=+\infty\)，\(N,R\) 沿原指定提取，允许只用一条无界 \(n\) 列。则每个指定支撑相都有
\[
             \boxed{\displaystyle\Delta_\xi\ge\sup_{L>0}g_L.}    \tag{94}
\]
证明。固定 \(\rho=e^{-L}\)，可取 \(\lambda=\lambda_s\to0\) 且满足所需条件，因为 \(h\to0\)。函数 \(-\log x\) 在 \([\rho,1]\) 上 Lipschitz，故
\[
   -\log w_0\ge\sum_{k=2}^{n-1}\min\{L,-\log(1-t_k)\}
                         -n(\lambda+b_*)/\rho .
\]
(92) 中的误差至多 \(n e_*\)。其含 \(a\) 的部分在固定盒先消失，余项除以 \(V\) 后小于任何固定指数。以 [第 84 轮 (V5)](../../2026-12-12/physical-axis84/AREA.md) 的 \(S_\tau\le C_\tau V\) 起步，再用 [原锥回传 (7)–(9)](../../2026-12-12/physical-cone83/CONE.md) 即得 (94)。也可沿 \(s=s_R=2n_R\tau\sim C\log R\) 取外层上极限。若另有 \(\sum_{k\in\mathcal A}w_k\widehat{\mathcal D}_k(q_k)\le V e^{-g s+o(s)}\)，则取 (94) 右端与 \(g\) 较小者，各项仍能保留符号。

例如只需 \(t_k\ge t>0\) 的位置占比至少 \(\zeta>0\)，其余位置完全不检验，就给 \(\zeta\log(1/(1-t))/(2\tau)\)。反过来，若没有共同正下端，则在大盒细格限序中，任一固定 \(t>0\) 的这些位置比例趋零。因而**均匀抽取距离的典型真三带**必须几乎完全重复地承载锚信息。这是未使用动态混合假设的必要后果。它不说明信息一定不小，见 [PREDICT](PREDICT.md) 对相对量和绝对可见度的同时控制。

本页没有证出十月格上的任一正 \(g_L\)。它给出一个可以直接用通常短圆、三次有界报告和指定极限检验的相对输入，无需每一步的相同收缩率。

