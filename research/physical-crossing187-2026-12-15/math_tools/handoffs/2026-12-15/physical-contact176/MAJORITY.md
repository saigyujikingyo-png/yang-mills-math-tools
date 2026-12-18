# 绝对多数和其余构形分开处理

沿 [CT34–45](ISOLATE.md)，仍用 [CT26–28](PAIR.md) 的 Hodge 计算，**不要求 \(c\to0\)**。对任意给定 \(0<\eta<1\) 和 \(D\) 选好阈值。取至多 \(M\) 维的 CT45 向量 \(v_j\)。在 16 段各读一次 CT45 输出。在这些输出中，取半径 \(4\epsilon\) 内邻居最多的一个向量 \(\widehat v\)（包括自身，平局取最早的）。若逾半输出距 \(v_j\) 至多 \(2\epsilon\)，则
\(\|\widehat v-v_j\|\le6\epsilon\)，因为两个逾半集合必相交。这里仅有 16 段，每段读 \(r=\lceil D\log X\rceil\) 次原报告。每次读数的细节及真实近端分布均可随格改变。

## 1　只有在多数开始失去时才微分

沿用 \(w_{hj},z_{hj}\)，**改用**门
\[
 t_j=\left[\sum_{h=0}^{m-1} z_{hj}-(m-2n)\right]_0^1,\qquad
 F^0=\sum_{j\in J} t_j v_j,\qquad
 F=F^0+(1-\sum_{j\in J}t_j)\widehat v .                  \tag{CT46}
\]
每次至多一个门非零。以下对 CT36 的保留行使用 CT13、14，取 \(a_*^2=X^{-\eta}\)，\(\gamma=\eta/2\)。这两式仅用 EC3、8、14。于是有同一保留号在至少 \(n\) 个位置出现坏票的总质量至多
\[
        C_D M X^{-n\eta/4}=o(1).
\]
这里的质量为 \(X_c\) 乘原概率。由大组错率和 CT36 的删号数
\[
       E\|F-v_A\|^2+E\|F-F^0\|^2\le C_D X^{-1+\eta}.
 \tag{CT47}
\]
只要 \(A\in J\)、所有大组 \(B_h=A\) 且没有上述多次坏票，\(t_A=1\) 即足够。不能从 CT47 自动把 \(\eta\) 换零。

固定源 \(h\)，求导所用的外事件为
\[
 {\cal H}_{hj}=
   \left\{m-2n-1<\sum_{l\ne h} z_{lj}<m-2n+1\right\}.
\]
只要 \(0<t_j<1\) 它必成立。以 \({\cal D}_0\) 表示固定 \(\widehat v\) 时的微分。依 [EC13](../physical-echo174/BRIDGE.md) 取外权，
\[
 v_0 E\|{\cal D}_0 F\|^2
     \le C X_c \sum_{h,j\in J}^{\prime}
        E J_{hj}{\bf1}_{{\cal H}_{hj}}\|v_j-\widehat v\|^2 .
 \tag{CT48}
\]
撇号只把 \(j\) 限在保留号中。常数依赖 \(\eta,m\) 和固定大组几何，**不依赖 \(D,\epsilon\)**。报告不读源的任何切口边。

在 CT48 的任一事件内，删去多次坏票后至少 \(m-2n\) 个非源组 \(z_{lj}>0\)，其中至多 \(n-1\) 个是假票。连同源 \(B_h=j\)，全圈不报 \(j\) 的组至多 \(3n-2\)。另一方面至多 \(m-2n\) 个非源组满票。故至少 \(2n-1\) 个非源组不满票，其中至多 \(n-1\) 个还报 \(j\)。**至少有一个非源组 \(a\) 不报 \(j\)**，允许它是零或被删号。对 \(a\) 取并立即有
\[
      X_c\sum_{h,j\in J}^{\prime}
          E J_{hj}{\bf1}_{{\cal H}_{hj}}\le C+o(1) .       \tag{CT49}
\]
用大组的 EC4–6 错率支付，主项也不含 \(D,\epsilon\)。
 
每个半段有 \(4n>3n-2\) 个组，故可各挑一个实际报 \(j\) 的位置。避开 \(h,a\) 所在的两段，还剩至少 14 段。在任一余下段，固定其左右半段两个报 \(j\) 的位置 \(l,l'\)。用 CT21 对应的整条内弧，其长度可以改变，报告及短步的位置不变。CT41–45 的证明逐字适用于任一这样的选择，步前步后的空隙只进端向量且与 \(h,a\) 分离。于是
\[
 X_c\sum_{j\in J}\Pr\{B_h=j,\ B_a\ne j,\ B_l=B_{l'}=j,\
                       \|Y_*-v_j\|>2\epsilon\}=o(1).       \tag{CT50}
\]
证明在两个 \(j\) 插入换主项，按 CT11 付 \(O_D(\xi^2)\)，外部 \(B_h=j,B_a\ne j\) 逐元受无插入的正核支配。主项内外分离，内段失败率由 CT45 一致为 \(o(1)\)。去掉该失败限制后外部主项总质量有界，因为换回时仍只花 \(O_D(\xi^2)\)，而 \(X_c\Pr(B_h\ne B_a)\le C\)。不需要用任何相对于罕见墙的似然比上界。对 \(a,l,l'\) 和段作有限并，CT48–50 给
\[
        \boxed{\quad v_0 E\|{\cal D}_0 F\|^2
                         \le C\epsilon^2+o(1).\quad}      \tag{CT51}
\]
有些构形不出现任何多数或经过多个对手。此时 CT46 只用外部报告，不对其硬决策直接收梯度平方。

## 2　真正的短时核替代增长中的热迹

按 CT26–28 使用 CT46 的两项。\(a\) 覆盖本页 \(16r\) 处记录，取外半径为固定小倍数的 \(L\)，因所有记录都放在组间空隙的中央部分，故离切口有与 \(r\) 无关的正距。重叠时只取最大值。于是 \(D(a)\le C r k_0/D_*\)，其中 \(D_*=\log(\lfloor L/64\rfloor/W)\)。由 CT47、51，
\[
 \boxed{\quad
   \sup_{0\le v\le C_0v_0}\sum_{j,k}w_{jk}(v) h^2(\mu_j,\mu_k)
      \le C(1+C_0)\epsilon^2
       + C_D(1+C_0)\left[X^{-1+\eta}
                      +{k_0 X^\eta\ell^2\over D_*}\right]
       +o(1).\quad}                                     \tag{CT52}
\]
\(C\) 依赖固定 \(\eta\)，不依赖 \(\epsilon\) 或 \(D\)。按每个固定 \(\epsilon\) 先取 \(D\) 再取固定的 \(q\)。于是对任何固定 \(\eta>0\)，
\[
 \boxed{\qquad 
    D_*\gg k_0 X^\eta\ell^2
          \quad\Longrightarrow\quad
 \sup_{0\le v\le C_0v_0}\sum_{j,k} w_{jk}(v)h^2(\mu_j,\mu_k)
                                        \longrightarrow0 .
 \qquad}                                                 \tag{CT53}
\]
本页 \(\gg\) 指右量除以左量趋零。也可要求 \(D_*\ge k_0 X^\eta\)，在证明中用更小的固定正指数。CT3 可以完全取消。报告时带宽度条件由此自动满足。实际最短的**积分**长度有 \(b'\asymp 1/\ell\)，但只需其核为真非负、与 \(W_q\) 同谱幂。相关的**热迹输入**均在固定正长上。对比 [XD34](../physical-diagonal176/ADAPTIVE.md)，此式的交区可厚得多，后者则同时处理斜法向并给出显式速率。本式限普通原轴。
 
## 3　逐对选择、固定余维

设 \({\cal F}\) 是一族均满足本页报告几何的读数。逐对选取得
\[
 d_{\cal F}(j,k)=\sup_{Y\in{\cal F}}
            h({\cal L}(Y\mid A=j),{\cal L}(Y\mid A=k)).
\]
按 [XD36–37](../physical-diagonal176/ADAPTIVE.md)，对任意固定 \(\theta>0\)，存在至多 \(C X\ell/\theta^2\) 份读数，令 \(C\) 为其合读，则 \(d_{\cal F}(j,k)\le h(\mu_j,\mu_k)+\theta\)。只用原号边缘的下端。可先将时间中心搬到同一层，因为
\(\sum_j\sup_\tau \Pr\{I_j=1,I_j\circ\tau=0\}=O(1/X)\)，两端按 \(p_j\) 平均后损失 \(o(1)\)。于是
\[
 \boxed{\qquad
 D_*\ge k_0 X^{1+\eta}\quad\Longrightarrow\quad
 \sup_{0\le v\le C_0v_0}\sum_{j,k} w_{jk}(v)d_{\cal F}(j,k)^2=o(1).
 \qquad}                                                 \tag{CT54}
\]
代 CT52 用更小正数 \(\eta/2\)。若另有 CT3，CT30 给条件 \(D_*\gg k_0 X\ell^2\)。以上每一处都仍可用 CT32 的首达和匹配结论。按 [NC19](../physical-closure176/README.md) 取转移图时也可要求所选对 \(w_{jk}(m_A)>0\)，其余误差同阶。
 
固定余维 \(d\in\{3,4\}\) 的交区，令 \(\rho_*=(w+4)/L\)。如 [XD41](../physical-diagonal176/ADAPTIVE.md)，设每个交区含普通时间法向，其他法向取坐标或整斜方向，并要求 \(d\) 个法向独立。以半径 \(w+4\) 内取一、外一倍线性降到零的格点权，则 \(D(a)\le C r k_0\rho_*^{d-2}\)。同一上端给
\[
 \begin{array}{c|c|c}
    &\text{一份共同报告}&\text{每对各选}\\ \hline
  c=O(1)& k_0 X^\eta\rho_*^{d-2}=o(1)&
           k_0 X^{1+\eta}\rho_*^{d-2}=o(1)\\
  c\le C X^{-\alpha}& k_0\ell \rho_*^{d-2}=o(1)&
           k_0 X\ell^2 \rho_*^{d-2}=o(1)
 \end{array}                                             \tag{CT55}
\]
每个表格条件均为相应加权距离平方趋零的充分条件。上行用 \(\eta/2\) 吸收对数。下行是 CT29 的固定 \(r\) 版本，交管的相对宽度趋零即可放入固定空隙。上行自动有 \(\rho_*\ell\to0\)。方盒同一 \(X\) 下可任意选择这些正宽，不能先看到辅助路径才挑选判定和原场支撑。
