import io

p = r'D:\OO\H200\CD3-VHH\reports\CD3-VHH_作业手册_v1.md'
s = io.open(p, encoding='utf-8').read()
fence = '```' + 'bash'
n = s.count(fence)
s = s.replace(fence, '**命令**\n\n' + fence)
io.open(p, 'w', encoding='utf-8').write(s)
print('blocks', n)
