# 第五矩的旧事件复用和下一批选列

[主稿](../../../../scalar/shear_cyclic_heat.md) · [有理记录](shear_cyclic_heat.json) · [四词补全原件](../cyclic-transfer/COMPLETION.md)

* 原 \(4^3,\beta=2.299188\) 盒在同一名义 .915 工作事件上给 \(15W_4/16-W_5>2.4134137294\cdot10^{-8}\)。空间环的旧验收下端已计入，原目标与任何一个具体试词下界分别报告。旧 72 条链的事后四词行仍跨零。
* 精确 99 态正负对照各有三种前缀。将源早一步的 \(Pv\) 补入，只加 \(a_1\) 两项和 \(W_2,W_3\)，已取得补齐 \(Pv,v\) 后整块热迹改善的 97% 以上。原反射面、符号、归一和纯度事件必须保持一致。若测 27 列，应在独立训练后对有符号的完整行留出新链。
* 这里的热迹补全取同一扇区的纯度下端超过一半。去掉此条件时，增加一个接近 1 的额外热权可能提高纯度。例如真空外有三十个 \(1/10\) 时纯度为 \(13/160\)，再加入 \(9/10\) 则升至 \(211/2401\)。极低纯度可改用[遗漏谱检验](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/53ff73d49c336eab4c7fb8245515601847be753b/research/propagated-inner-arms-2026-12-03/scalar/shear_omitted_floor.md)并先审查容量。

从解压根目录运行，只需 Python 标准库。数值以分数和 \(10^{-18}\) 为单位的整数输出，读取上游验收摘要和精确模型输入，不修改数据。

~~~sh
python3 -B -m scalar.shear_cyclic_heat
~~~

在原研究目录还从旧留出帧重算 spatial-tail 验收摘要，复出 [原 cyclic-transfer 包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/cyclic-transfer-2026-12-03) 的 completion 和 extension 两份报告。本站补充包不含原模拟或全部上游依赖。12 月 3 日使用项目来源缓存并核看 [Barca 等的两层计算](https://arxiv.org/abs/2406.12656)及 [Della Morte 与 Giusti 的对称性方法](https://arxiv.org/abs/1012.2562)，只参考测量组织。前者研究 SU(3)，这里没有采用其统计效率或动力学结论。
