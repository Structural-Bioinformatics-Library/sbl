---
title: Downloads
author: tdreyfus
layout: page
---

<table>
{% for snapshot in site.static_files %}
     {% if snapshot.path contains 'downloads/sbl-' %}
     {% if snapshot.extname contains '.zip' %}
  <tr>
    <td align="left">
      <a href="{{ snapshot.path | remove: "/downloads/" }}" onclick="var that=this;_gaq.push(['_trackEvent','{{ snapshot.path | remove: "/downloads/" | remove : ".zip"}}','ZIP',this.href]);setTimeout(function(){location.href=that.href;},200);return false;">   {{ snapshot.path | remove: "/downloads/"}} </a>
    </td>
    <td align="right">
      <a href="{{ snapshot.path | remove: "/downloads/" | replace: ".zip", ".tgz" }}" onclick="var that=this;_gaq.push(['_trackEvent','{{ snapshot.path | remove: "/downloads/" | remove : ".zip"}}','TGZ',this.href]);setTimeout(function(){location.href=that.href;},200);return false;">   {{ snapshot.path | remove: "/downloads/" | replace: ".zip", ".tgz" }}  </a>
    </td>
  </tr>
   {% endif %}
   {% endif %}
{% endfor %}
</table>
