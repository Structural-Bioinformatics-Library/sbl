---
title: Downloads
author: tdreyfus
layout: page
---

<table>
{% loop_directory directory:archives/snapshots iterator:tarball filter:*.zip sort:descending %}
<tr><td align="left"><a href="/archives/snapshots/{{ tarball }}.zip" onclick="var that=this;_gaq.push(['_trackEvent','{{ tarball }}','ZIP',this.href]);setTimeout(function(){location.href=that.href;},200);return false;">   {{ tarball }}.zip   </a></td><td align="right"><a href="/archives/snapshots/{{ tarball }}.tgz" onclick="var that=this;_gaq.push(['_trackEvent','{{ tarball }}','TGZ',this.href]);setTimeout(function(){location.href=that.href;},200);return false;">   {{ tarball }}.tgz   </a></td></tr>
{% endloop_directory %}
</table>