"""Size the Streamlit workbench using the current browser viewport."""

import streamlit as st


_page_scrollbars = st.components.v2.component(
    "workbench_scrollbars",
    isolate_styles=False,
    html="""<div class="workbench-page-scroll" hidden>
      <div data-axis="x" role="scrollbar" aria-label="网页横向滚动条" aria-orientation="horizontal"
           aria-controls="stMain" aria-valuemin="0" aria-valuenow="0" tabindex="0"><span></span></div>
      <div data-axis="y" role="scrollbar" aria-label="网页纵向滚动条" aria-orientation="vertical"
           aria-controls="stMain" aria-valuemin="0" aria-valuenow="0" tabindex="0"><span></span></div>
    </div>
    <div class="workbench-display-controls" role="group" aria-label="网页显示大小" hidden>
      <button type="button" data-action="smaller" aria-label="缩小网页内容">−</button>
      <output aria-live="polite">100%</output>
      <button type="button" data-action="larger" aria-label="放大网页内容">+</button>
      <button type="button" data-action="fit" aria-pressed="false">适应窗口</button>
      <button type="button" data-action="reset" aria-label="恢复默认网页大小">恢复默认</button>
    </div>""",
    js=r"""
const mounts = new WeakMap();
const portalId = "workbench-viewport-controls";
const unmountEvent = "workbench-viewport-unmount";

export default function ({ parentElement }) {
    if (mounts.has(parentElement)) return mounts.get(parentElement);

    const main = parentElement.closest('[data-testid="stMain"]');
    const app = main?.closest('[data-testid="stApp"]');
    const template = parentElement.querySelector(".workbench-display-controls");
    const scrollTemplate = parentElement.querySelector(".workbench-page-scroll");
    if (!main || !template) return;

    const previous = document.getElementById(portalId);
    previous?.dispatchEvent(new Event(unmountEvent));
    previous?.remove();
    // A hot reload can replace an older version with overlay scrollbars.
    delete main.dataset.workbenchScrollbars;
    document.querySelectorAll("body > .workbench-page-scroll, body > .workbench-display-controls")
        .forEach(element => element.remove());
    const controls = template.cloneNode(true);
    const rails = scrollTemplate.cloneNode(true);
    controls.id = portalId;
    document.body.append(controls, rails);
    const smaller = controls.querySelector('[data-action="smaller"]');
    const larger = controls.querySelector('[data-action="larger"]');
    const fit = controls.querySelector('[data-action="fit"]');
    const reset = controls.querySelector('[data-action="reset"]');
    const percentLabel = controls.querySelector("output");
    let frame = 0;
    const listeners = new AbortController();
    const options = { signal: listeners.signal };
    const preferenceKey = "workbench.display-size";
    const pageElements = [];
    for (let ancestor = main; ancestor; ancestor = ancestor.parentElement) {
        pageElements.push(ancestor);
    }
    const minPercent = 50;
    const maxPercent = 150;
    const clampPercent = value => Math.max(minPercent, Math.min(maxPercent, value));
    let preference = "fit";
    let appliedPercent = 100;
    try {
        const saved = sessionStorage.getItem(preferenceKey);
        if (/^\d+$/.test(saved ?? "")) preference = clampPercent(Number(saved));
    } catch {
        // Sizing also works without browser storage.
    }

    function pageScrollTarget(horizontal) {
        const root = document.scrollingElement;
        return pageElements.find(element => {
            const overflow = horizontal ? element.scrollWidth - element.clientWidth
                : element.scrollHeight - element.clientHeight;
            if (overflow <= 1) return false;
            const style = getComputedStyle(element);
            return element === root || ["auto", "scroll", "overlay"].includes(
                horizontal ? style.overflowX : style.overflowY
            );
        }) ?? main;
    }

    function scrollbar(axis, horizontal) {
        const rail = rails.querySelector(`[data-axis="${axis}"]`);
        const thumb = rail.firstElementChild;
        let pointer = null;
        let grab = 0;
        let limit = 0;
        let travel = 0;
        let target = main;
        const extent = () => horizontal ? rail.clientWidth : rail.clientHeight;
        const viewportExtent = () => horizontal ? target.clientWidth : target.clientHeight;
        const contentExtent = () => horizontal ? target.scrollWidth : target.scrollHeight;
        const offset = () => horizontal ? target.scrollLeft : target.scrollTop;
        const setOffset = value => {
            if (horizontal) target.scrollLeft = value;
            else target.scrollTop = value;
        };
        const coordinate = event => {
            const bounds = rail.getBoundingClientRect();
            return horizontal ? event.clientX - bounds.left : event.clientY - bounds.top;
        };

        function update() {
            if (pointer === null) target = pageScrollTarget(horizontal);
            const length = extent();
            limit = Math.max(0, contentExtent() - viewportExtent());
            const ratio = limit ? viewportExtent() / contentExtent() : 1;
            const thumbSize = Math.min(length, Math.max(40, Math.round(length * ratio)));
            travel = length - thumbSize;
            const thumbOffset = limit ? Math.round(offset() / limit * travel) : 0;
            thumb.style[horizontal ? "width" : "height"] = `${thumbSize}px`;
            thumb.style.transform = horizontal ? `translateX(${thumbOffset}px)` : `translateY(${thumbOffset}px)`;
            rail.setAttribute("aria-valuemax", String(limit));
            rail.setAttribute("aria-valuenow", String(Math.round(offset())));
            rail.setAttribute("aria-disabled", String(!limit));
            rail.tabIndex = limit ? 0 : -1;
        }
        function moveTo(position) {
            if (travel > 0) setOffset((position - grab) / travel * limit);
        }
        rail.addEventListener("pointerdown", event => {
            if (!limit || event.button !== 0 || pointer !== null) return;
            const position = coordinate(event);
            grab = event.target === thumb ? position - offset() / limit * travel : (extent() - travel) / 2;
            pointer = event.pointerId;
            rail.setPointerCapture(pointer);
            rail.focus({preventScroll: true});
            moveTo(position);
            event.preventDefault();
        }, options);
        rail.addEventListener("pointermove", event => {
            if (event.pointerId === pointer) moveTo(coordinate(event));
        }, options);
        rail.addEventListener("lostpointercapture", () => { pointer = null; }, options);
        rail.addEventListener("keydown", event => {
            const direction = horizontal ? ["ArrowLeft", "ArrowRight"] : ["ArrowUp", "ArrowDown"];
            const towardEnd = direction.indexOf(event.key);
            const positions = {Home: 0, End: limit, PageUp: offset() - viewportExtent(),
                               PageDown: offset() + viewportExtent()};
            if (towardEnd !== -1) setOffset(offset() + (towardEnd === 0 ? -40 : 40));
            else if (Object.hasOwn(positions, event.key)) setOffset(positions[event.key]);
            else return;
            event.preventDefault();
        }, options);
        return update;
    }

    const updateHorizontal = scrollbar("x", true);
    const updateVertical = scrollbar("y", false);
    function syncScroll() {
        updateHorizontal();
        updateVertical();
    }

    function unpinApp() {
        if (!app) return;
        delete app.dataset.workbenchVisualViewport;
        for (const property of ["--workbench-visual-viewport", "--workbench-visual-width", "--workbench-visual-height"]) {
            app.style.removeProperty(property);
        }
    }

    function syncSize() {
        const viewport = window.visualViewport;
        const viewLeft = viewport?.offsetLeft ?? 0;
        const viewTop = viewport?.offsetTop ?? 0;
        const viewRight = (viewport?.offsetLeft ?? 0) + (viewport?.width ?? window.innerWidth);
        const viewBottom = (viewport?.offsetTop ?? 0) + (viewport?.height ?? window.innerHeight);
        if (app && viewport && (viewport.width < window.innerWidth - 2 || viewport.height < window.innerHeight - 2)) {
            app.style.setProperty("--workbench-visual-viewport",
                `${viewTop}px auto auto ${viewLeft}px`);
            app.style.setProperty("--workbench-visual-width", `${viewport.width}px`);
            app.style.setProperty("--workbench-visual-height", `${viewport.height}px`);
            app.dataset.workbenchVisualViewport = "active";
        } else if (app?.dataset.workbenchVisualViewport) {
            unpinApp();
        }
        const size = Math.max(16, Math.ceil(18 / (window.devicePixelRatio * (viewport?.scale ?? 1))));
        const gap = Math.max(3, Math.ceil(5 / (window.devicePixelRatio * (viewport?.scale ?? 1))));
        main.style.setProperty("--workbench-scroll-size", `${size}px`);
        const bounds = main.getBoundingClientRect();
        const left = Math.max(viewLeft, bounds.left);
        const right = Math.min(viewRight, bounds.right);
        const top = Math.max(viewTop, bounds.top);
        const bottom = Math.min(viewBottom, bounds.bottom);
        const visible = right > left + size && bottom > top + size;
        rails.hidden = !visible;
        if (visible) main.dataset.workbenchScrollbars = "custom";
        else delete main.dataset.workbenchScrollbars;
        rails.style.inset = `${top}px ${window.innerWidth - right + gap}px ${window.innerHeight - bottom + gap}px ${left}px`;
        rails.style.setProperty("--workbench-scroll-size", `${size}px`);
        const width = Math.min(main.clientWidth, Math.min(viewRight, bounds.right)
            - left - size - gap);
        if (width > 0) {
            const preferredWidth = 42 * parseFloat(getComputedStyle(document.documentElement).fontSize);
            const fittedPercent = Math.max(75, Math.min(100, Math.floor(100 * width / preferredWidth)));
            appliedPercent = preference === "fit" ? fittedPercent : preference;
            const contentWidth = Math.floor(width * 100 / Math.min(fittedPercent, appliedPercent));
            main.style.setProperty("--workbench-page-zoom", String(appliedPercent / 100));
            main.style.setProperty("--workbench-content-width", `${contentWidth}px`);
        }
        percentLabel.value = `${appliedPercent}%`;
        smaller.disabled = appliedPercent <= minPercent;
        larger.disabled = appliedPercent >= maxPercent;
        fit.setAttribute("aria-pressed", String(preference === "fit"));
        controls.style.right = `${window.innerWidth - viewRight + size + gap + 8}px`;
        controls.style.bottom = `${window.innerHeight - viewBottom + size + gap + 8}px`;
        controls.style.maxWidth = `${Math.max(0, (viewport?.width ?? window.innerWidth) - size - 16)}px`;
        controls.hidden = false;
        syncScroll();
    }

    function scheduleSize() {
        if (frame) return;
        frame = requestAnimationFrame(() => {
            frame = 0;
            syncSize();
        });
    }

    function changeSize(value) {
        preference = value;
        try {
            sessionStorage.setItem(preferenceKey, String(value));
        } catch {
            // Sizing also works without browser storage.
        }
        syncSize();
    }

    smaller.addEventListener("click", () => changeSize(clampPercent(appliedPercent - 10)), options);
    larger.addEventListener("click", () => changeSize(clampPercent(appliedPercent + 10)), options);
    fit.addEventListener("click", () => changeSize("fit"), options);
    reset.addEventListener("click", () => {
        changeSize("fit");
        for (const element of pageElements) element.scrollTo({ left: 0, top: 0, behavior: "instant" });
    }, options);
    window.addEventListener("resize", scheduleSize, options);
    window.visualViewport?.addEventListener("resize", scheduleSize, options);
    window.visualViewport?.addEventListener("scroll", scheduleSize, options);
    document.addEventListener("scroll", event => {
        if (event.target === main) syncScroll();
        else if (event.target === document || pageElements.includes(event.target)) scheduleSize();
    }, { ...options, passive: true, capture: true });
    const resize = new ResizeObserver(scheduleSize);
    resize.observe(main);
    const content = main.querySelector('[data-testid="stMainBlockContainer"]');
    if (content) resize.observe(content);
    syncSize();

    function cleanup() {
        if (listeners.signal.aborted) return;
        listeners.abort();
        resize.disconnect();
        cancelAnimationFrame(frame);
        if (document.getElementById(portalId) === controls) {
            delete main.dataset.workbenchScrollbars;
            unpinApp();
            main.style.removeProperty("--workbench-scroll-size");
            main.style.removeProperty("--workbench-page-zoom");
            main.style.removeProperty("--workbench-content-width");
        }
        controls.remove();
        rails.remove();
        mounts.delete(parentElement);
    }
    controls.addEventListener(unmountEvent, cleanup, { once: true });
    mounts.set(parentElement, cleanup);
    return cleanup;
}
""",
)


def show_page_scrollbars():
    _page_scrollbars(key="workbench_scrollbars")
