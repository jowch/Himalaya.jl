const CLASS_MEMBERS = new Set(["className", "classList", "toHaveClass", "toContainClass", "getElementsByClassName"]);
const ATTRIBUTE_CALLS = new Set(["getAttribute", "hasAttribute", "toHaveAttribute"]);
const SELECTOR_CALLS = new Set(["querySelector", "querySelectorAll", "closest", "matches", "locator", "waitForSelector", "$", "$$", "click"]);

function textOf(node) {
  if (node?.type === "Literal" && typeof node.value === "string") return node.value;
  if (node?.type === "TemplateLiteral") return node.quasis.map((q) => q.value.cooked ?? "").join("x");
  return null;
}

function selectsByClass(selector) {
  if (/^\s*(text|xpath)=/.test(selector)) return false;
  const unquoted = selector.replace(/"[^"]*"|'[^']*'/g, "x");
  return /\[\s*class\s*[\]~|^$*=]/.test(unquoted) || /\.-?[_a-zA-Z]/.test(unquoted.replace(/\[[^\]]*\]/g, ""));
}

const rule = {
  meta: {
    type: "problem",
    docs: { description: "Tests never read CSS classes. See test/AGENTS.md." },
    schema: [],
    messages: {
      classRead: "Tests don't read CSS classes: they change whenever styling does, and JSDOM applies no CSS, so they prove nothing about the look. Assert a role, or an aria-* or data-* attribute the component exposes, or check the real style in Playwright with toHaveCSS. See test/AGENTS.md.",
    },
  },
  create(context) {
    return {
      MemberExpression(node) {
        if (!node.computed && CLASS_MEMBERS.has(node.property.name)) context.report({ node: node.property, messageId: "classRead" });
      },
      CallExpression(node) {
        const called = node.callee.type === "MemberExpression" ? node.callee.property.name : undefined;
        const text = textOf(node.arguments[0]);
        if (text === null) return;
        if ((ATTRIBUTE_CALLS.has(called) && text === "class") || (SELECTOR_CALLS.has(called) && selectsByClass(text))) {
          context.report({ node: node.arguments[0], messageId: "classRead" });
        }
      },
    };
  },
};

export default { meta: { name: "himalaya-class-reads" }, rules: { "no-class-reads": rule } };
