import { defineConfig } from 'vitepress'
import project from '../../package.json'

export default defineConfig({
  lang: 'zh-CN',
  title: project.displayName,
  description: project.description,
  cleanUrls: true,
  lastUpdated: true,
  themeConfig: {
    nav: [
      { text: '项目概览', link: '/guide/overview' },
      { text: '系统设计', link: '/design/system-architecture' },
      { text: '开发流程', link: '/development/workflow' },
      { text: '设计决策', link: '/decisions/' },
    ],
    sidebar: [
      {
        text: '项目',
        items: [{ text: '项目概览', link: '/guide/overview' }],
      },
      {
        text: '系统设计',
        items: [
          { text: '系统架构', link: '/design/system-architecture' },
          { text: '业务流程', link: '/design/workflow' },
          { text: '接口与数据契约', link: '/design/interfaces' },
          { text: 'RKO-LIO 重力约束拆解', link: '/design/rko-lio-gravity' },
          { text: '地图规范漂移与入图解耦（提议）', link: '/design/map-gauge-drift' },
        ],
      },
      {
        text: '开发',
        items: [
          { text: '开发流程', link: '/development/workflow' },
          { text: '环境与启动', link: '/development/getting-started' },
        ],
      },
      {
        text: '设计决策',
        items: [
          { text: '决策记录', link: '/decisions/' },
          { text: 'ADR-0001 开发/测试集冻结与仓库边界', link: '/decisions/0001-dev-test-split-and-repo-scope' },
          { text: 'ADR-0002 投稿关卡制与 Boreas-RT', link: '/decisions/0002-target-venue-and-gates' },
          { text: 'ADR-0003 通用入图解耦（提议）', link: '/decisions/0003-generic-map-insertion-decoupling' },
        ],
      },
    ],
    search: { provider: 'local' },
    outline: { level: [2, 3], label: '本页目录' },
    docFooter: { prev: '上一页', next: '下一页' },
    lastUpdated: { text: '最后更新于' },
    returnToTopLabel: '返回顶部',
    sidebarMenuLabel: '菜单',
    darkModeSwitchLabel: '主题',
  },
})
