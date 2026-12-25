(() => {
  function initialize() {
    const tools = document.querySelector(".mpd-tools");
    if (tools) {
      const cards = [...document.querySelectorAll(".mpd-card")];
      const fields = [...tools.querySelectorAll("input, select")];
      const state = new URL(location.href);
      const empty = document.querySelector(".mpd-empty");
      const update = () => {
        let count = 0;
        for (const card of cards) {
          const content = (card.textContent + " " + card.dataset.tags).toLowerCase();
          card.hidden = !fields.every(field => field.name
            ? !field.value || card.dataset[field.name] === field.value
            : field.value.trim().toLowerCase().split(/\s+/).every(word => content.includes(word)));
          if (!card.hidden) count++;
        }
        tools.querySelector("output").textContent = count + " / " + cards.length;
        empty.hidden = count !== 0;
      };
      for (const field of fields) {
        const key = field.name || "example";
        field.value = state.searchParams.get(key) || "";
        if (field.selectedIndex === -1) field.selectedIndex = 0;
        field.addEventListener("input", () => {
          update();
          field.value ? state.searchParams.set(key, field.value) : state.searchParams.delete(key);
          if (/^https?:$/.test(location.protocol)) history.replaceState(null, "", state);
        });
      }
      empty.querySelector("button").onclick = () => {
        for (const field of fields) {
          field.value = "";
          field.dispatchEvent(new Event("input"));
        }
        fields[0]?.focus();
      };
      tools.hidden = false;
      update();
    }
    for (const list of document.querySelectorAll(".mpd-used-by")) {
      const links = list.querySelectorAll("a");
      if (links.length < 4) continue;
      const details = document.createElement("details");
      const summary = document.createElement("summary");
      summary.textContent = "Examples (" + links.length + ")";
      list.before(details);
      list.querySelector("strong").remove();
      details.append(summary, list);
    }
    function copyButton(target, label, content) {
      const button = document.createElement("button");
      button.type = "button";
      button.title = label;
      button.setAttribute("aria-label", label);
      button.className = "mpd-copy";
      const icon = document.createElement("i");
      icon.className = "fa-regular fa-copy";
      icon.setAttribute("aria-hidden", "true");
      button.append(icon);
      button.onclick = async () => {
        try {
          await navigator.clipboard.writeText(content || target.innerText.trimEnd());
          icon.className = "fa-solid fa-check";
          setTimeout(() => icon.className = "fa-regular fa-copy", 1800);
        } catch {
          window.getSelection().selectAllChildren(target);
        }
      };
      if (content) target.append(button);
      else target.after(button);
    }
    if (navigator.clipboard) {
      for (const code of document.querySelectorAll(".mpd-command code, .bd-article div.highlight > pre")) {
        if (code.closest(".sphx-glr-script-out") || code.parentNode.querySelector(".copybtn")) continue;
        copyButton(code, "Copy code");
      }
      for (const signature of document.querySelectorAll(".bd-article dl.py:is(.class,.function,.exception) > dt.sig[id]")) {
        const match = signature.id.match(/^([a-zA-Z_]\w*(?:\.\w+)*)\.(\w+)$/);
        const name = signature.querySelector(".sig-name");
        if (match && name && !signature.closest("dd")) {
          copyButton(signature, "Copy import", "from " + match[1] + " import " + match[2]);
        }
      }
    }
    for (const frame of document.querySelectorAll('.bd-article iframe[allowfullscreen], .bd-article iframe[src*="/_static/gallery/"]')) {
      if (!frame.requestFullscreen) continue;
      const button = document.createElement("button");
      button.className = "mpd-expand";
      button.textContent = "⛶  Full screen";
      button.onclick = () => frame.requestFullscreen();
      frame.before(button);
    }
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", initialize);
  else initialize();
})();
