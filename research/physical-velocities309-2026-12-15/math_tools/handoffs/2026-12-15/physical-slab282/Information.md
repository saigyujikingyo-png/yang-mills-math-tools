# 正重叠下哪些样本必须付费

沿 [SG12–15](Generate.md)、[L1–3](Long.md)、[Q1–4](Quantum.md)。以下代价都用自然对数。记录的非负公共部分 \(M\le\mathcal P,\mathcal Q\) 可以任意选择。可先限制在物理支或关心的失败集，再与生成律取共同部分。这里不另要求生成律能识别支别。

## 1　一次公开编号允许在所有桥上复用

设生成律取 \(z\) 的概率 \(a_z>0\)，给 \(z\) 后用 SG12 的前史乘积核产生记录 \(W\)。把 \(\mathcal Q\) 后验附在 \(M\) 上得到 \(M_z\le a_z Q_z\)，记 \(\alpha_z=M_z(1)\)，\(\alpha=\sum\alpha_z\)。不论 \(Q_z\) 中的后续选择如何依赖已有记录，
\[
 \boxed{\quad
 \int D_*\,dM\ \le\
 \sum_z\alpha_z\left(\log\frac1{a_z}
                              +2\log\frac{a_z}{\alpha_z}\right)
 \ \le\ \sum_z\alpha_z\log\frac1{a_z}
                        +2\alpha\log\frac1\alpha .
 \quad}                                                        \tag{I1}
\]
零质量项为零。第一式对每个 \(z\) 单独用 SG12，
\[
 E_{M_z/\alpha_z}\exp(D_*/2)
 \le\alpha_z^{-1}\sqrt{a_z}\int e^{D_*/2}\sqrt{d\mathcal P\,d Q_z}
 \le\sqrt{a_z}/\alpha_z.
\]
再用 Jensen。第二式是 \(D((\alpha_z/\alpha)_z\Vert a)\ge0\)。正权下第一笔至多 \(H(a)\)，故平均前缀码长乘 \(\log2\) 也受同一下端。若 \(M_z\) 集中在很少的编号上，第一式可更强。例取真律均匀于 \(N=r m^2\) 个对角字母，共享 \(r\) 个等权号，给号后各端独立均匀抽本组 \(m\) 个字母，各组不交。全重叠的 \(\alpha_z=1/(rm)\)，I1 两步都取等。因此第二笔前的 2 不能普遍减小。

若生成律是有符号和，先按 \(|a_z|dQ_z/\sum|a_j|dQ_j\) 分配 \(M\)。第一式将 \(a_z\) 换成绝对值仍成立，第二式末项另加 \(2\alpha\log\sum|a_z|\)，也可直接用 SG12。不能把有符号权当作免费随机源。

## 2　有连续共享变量或付剩余条件互信息时

对任意生成律，允许另带一个隐藏变量 \(Z\)，只要求相应条件概率存在。定义
\[
 {\cal I}(Q\mid Z)=\sum_{\text{计分对 }i} I_Q(A_i:B_i\mid H_i,Z)
\]
其中 \(H_i\) 是此前**所有**公开记录，包括盒与桥之间整次自由公布的资料。令 \({\cal I}(Q)\) 表示不用 \(Z\)。逐步给出
\[
 \mathcal I(Q)\le I_Q(Z;W)+\mathcal I(Q\mid Z).
\]
这是因为每步减少量为
\(I(Z;A_i\mid H_i)+I(Z;B_i\mid H_i)-I(Z;A_iB_i\mid H_i)\)，至多最后一项的绝对值。用 [Q3 的末段](Quantum.md) 只需熵链式即得
\[
 \int D_*\,dM \le I_Q(Z;W)+\mathcal I(Q\mid Z)
              +h_2(\alpha)+\alpha\log(1/\alpha).                  \tag{I2}
\]
这允许近似条件独立和无限字母表。无公共变量也可用 \(\mathcal I(Q)\)。若把 \(Z\) 放在**真律**上并取 \(M=\mathcal P\)，L2 提供一条纯粹的原场检验。在未筛选圆且短圆盒弱的条件下，所有分解都满足
\[
      I_\mathcal P(Z;W)+{\cal I}(\mathcal P\mid Z)
                \ \ge\ (1-o(1))K L .
\]
给定全部端片已在前史内，把它们再叫作一次共同编号并不能使真桥内部的剩余项消失。反过来若能证一份上端 \((1-\epsilon)KL\)，就排除此支。此结论不需要实际构造抽样器。

## 3　初态谱尾与每条记录的费用

[Q2](Quantum.md) 可避开初态的极小 Schmidt 系数。仍取同一生成协议，初态平方系数为 \(\lambda_j\)，沿公开记录的实际费用为 \(\Lambda\)。任意实数 \(0\le u<t\) 有
\[
 \boxed{\quad
 M\{D_*-\Lambda\ge t\}^{1/2}
 \ \le\
 e^{-(t-u)/4}+
       \left(\sum_{0<\lambda_j<e^{-u}}\lambda_j\right)^{1/2}.
 \quad}                                                         \tag{I3}
\]
确实将初态分成 \(\lambda_j\ge e^{-u}\) 与其余两部分，不重新归一，各自的输出密度记 \(q_0,q_1\)。线性仪器在同一公开记录上的输出模长有 \(\sqrt q\le\sqrt{q_0}+\sqrt{q_1}\)。故
\(\sqrt{\min(p,q)}\le\sqrt{\min(p,q_0)}+\sqrt{q_1}\)。在所选事件上用二范三角。主部秩至多 \(e^u\)，初态范数至多一，Q2 对此次概率给 \(\int_E\min(p,q_0)\le e^{(u-t)/2}\)。另一部分积分就是原尾质量。此处没有把干涉项当成概率混合。

例如 \(D_*\ge A-o_{\Pr}(A)\)、\(A\to\infty\)，正重叠有质量至少 \(\alpha>0\) 落在 \(\Lambda\le\theta A\) 的记录上，\(0\le\theta<1\)。若该重叠取自上述下端成立的支，则每个 \(0<\epsilon<1-\theta\) 都有
\[
        \sum_{\lambda_j<e^{-(1-\theta-\epsilon)A}}\lambda_j
                         \ \ge\ \alpha-o(1).
\]
只在极小总质量上铺开巨秩因而不够。纯态资源是生成模型的付费方式。没有把物理热谱直接当作它的初态谱。
